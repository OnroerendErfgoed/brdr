"""Downloading reference data: HTTP session, OGC API Features / WFS paging and partitioning."""

import hashlib
import json
import math
import os.path
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor
from concurrent.futures import as_completed

import geopandas as gpd
import requests
from requests import Session
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from brdr.logger import get_logger
from brdr.constants import DOWNLOAD_LIMIT
from brdr.geometry.convert import from_crs
from brdr.geometry.convert import geodataframe_to_geojson
from brdr.geometry.shapes import get_bbox
from brdr.geometry.shapes import get_partitions
from brdr.geometry.convert import gml_response_to_geojson
from brdr.geometry.convert import require_crs
from brdr.geometry.convert import to_crs
from brdr.logger import LOGGER
from brdr.utils.features import make_feature_collection

log = get_logger(__name__)

DEFAULT_REQUEST_TIMEOUT = 60


class ReferenceServiceUnavailableError(ConnectionError):
    """
    Raised when reference data cannot be loaded because the web service that
    provides it is unavailable (unreachable, timing out, returning an HTTP
    error or a response that is not the expected data).

    It is a `ConnectionError` (so also an `OSError`): code that already
    handles network errors keeps working. The message names the data source
    and the endpoint, so the user knows the problem lies with the external
    service and not with their input.

    Attributes
    ----------
    source : str
        Human-readable name of the data source.
    url : str
        The endpoint that could not be used.
    """

    def __init__(self, source: str, url: str, reason: str):
        self.source = source
        self.url = url
        self.reason = reason
        super().__init__(
            f"Reference data could not be loaded: the data source endpoint of "
            f"{source} is unavailable ({url}): {reason}. This is a problem "
            f"with the external service, not with your input; try again "
            f"later or use another reference source."
        )

    def __reduce__(self):
        # Keeps the error picklable (e.g. across process pools).
        return type(self), (self.source, self.url, self.reason)


_HTTP_SESSION: Session | None = None
_HTTP_SESSION_LOCK = threading.Lock()


def get_http_session() -> Session:
    """
    Return a shared HTTP session with connection pooling and retries.
    """
    global _HTTP_SESSION
    if _HTTP_SESSION is not None:
        return _HTTP_SESSION
    with _HTTP_SESSION_LOCK:
        if _HTTP_SESSION is not None:
            return _HTTP_SESSION
        session = requests.Session()
        retry = Retry(
            total=3,
            connect=3,
            read=3,
            status=3,
            backoff_factor=0.5,
            status_forcelist=(429, 500, 502, 503, 504),
            allowed_methods=frozenset({"GET"}),
            raise_on_status=False,
        )
        adapter = HTTPAdapter(
            max_retries=retry,
            pool_connections=32,
            pool_maxsize=64,
        )
        session.mount("http://", adapter)
        session.mount("https://", adapter)
        _HTTP_SESSION = session
    return _HTTP_SESSION


def _parse_feature_collection_response(
    response, base_url=None, params=None, request_timeout=DEFAULT_REQUEST_TIMEOUT
):
    """
    Parse an HTTP response into a GeoJSON FeatureCollection-like dictionary.

    Strategy:
    1. Try JSON first (preferred for OGC API Features and JSON-capable WFS).
    2. Fallback to in-memory GML/XML parsing using GeoPandas.
    3. Last fallback: re-fetch through `gml_response_to_geojson` when URL/params are available.
    """
    try:
        data = response.json()
        if isinstance(data, dict):
            return data
    except Exception:
        pass

    tmp_path = None
    gml_read_error = None
    try:
        # Reading GML from BytesIO makes GeoPandas/pyogrio use a /vsimem path.
        # GDAL builds used in some package environments cannot identify that
        # virtual file as GML, even though the same document is readable from
        # a regular .gml file.
        with tempfile.NamedTemporaryFile(suffix=".gml", delete=False) as tmp:
            tmp.write(response.content)
            tmp_path = tmp.name
        gdf = gpd.read_file(tmp_path, driver="GML")
        return geodataframe_to_geojson(gdf)
    except Exception as exc:
        gml_read_error = exc
        if base_url is not None:
            try:
                return gml_response_to_geojson(
                    base_url, params or {}, timeout=request_timeout
                )
            except Exception as fallback_exc:
                raise fallback_exc from gml_read_error
        raise
    finally:
        if tmp_path and os.path.exists(tmp_path):
            os.remove(tmp_path)


def _request_with_outputformat_fallback(
    base_url,
    params=None,
    headers=None,
    request_timeout=DEFAULT_REQUEST_TIMEOUT,
    session: Session | None = None,
):
    """
    Request helper that retries once without `outputFormat` when unsupported.

    Only a client error (4xx, except 429) can mean an unsupported
    `outputFormat`; a server error or rate limit has already been retried by
    the session and is raised directly.
    """
    if session is None:
        session = get_http_session()
    local_params = (params or {}).copy()
    response = session.get(
        base_url, params=local_params, headers=headers, timeout=request_timeout
    )
    if response.ok:
        return response, local_params

    rejected_request = 400 <= response.status_code < 500 and (
        response.status_code != 429
    )
    if rejected_request and "outputFormat" in local_params:
        LOGGER.info(
            "Request failed with outputFormat=%s; retrying without outputFormat.",
            local_params.get("outputFormat"),
        )
        local_params.pop("outputFormat", None)
        response_retry = session.get(
            base_url, params=local_params, headers=headers, timeout=request_timeout
        )
        if response_retry.ok:
            return response_retry, local_params
        response_retry.raise_for_status()

    response.raise_for_status()
    return response, local_params


def _next_link(data):
    """The href of the 'next' link of an OGC API Features page, or None."""
    return next(
        (
            link.get("href")
            for link in data.get("links", [])
            if isinstance(link, dict) and link.get("rel") == "next"
        ),
        None,
    )


def fetch_all_ogc_features(
    base_url,
    params=None,
    headers=None,
    max_pages=math.inf,
    max_workers=None,
    request_timeout=DEFAULT_REQUEST_TIMEOUT,
    session: Session | None = None,
):
    """
    Fetches all features from an OGC Feature API using parallel requests where possible.

    If the API provides 'numberMatched', the function calculates all offsets and
    fetches pages in parallel. If not, it falls back to sequential cursor-based
    pagination via 'next' links.

    Parameters
    ----------
    base_url : str
        URL of the /items endpoint of the OGC API.
    params : dict, optional
        Query parameters for the API request. Default is None.
    headers : dict, optional
        Optional headers (e.g., Accept: application/json).
    max_pages : int or math.inf, optional
        Maximum number of pages to fetch. Default is math.inf.
    max_workers : int, optional
        Maximum number of concurrent threads for parallel fetching. Default is None.

    Returns
    -------
    list
        A list containing all features retrieved from the API, in page order.

    Raises
    ------
    RuntimeError
        When one or more pages could not be retrieved: an incomplete
        collection would silently give wrong results.
    """
    if params is None:
        params = {}
    if headers is None:
        headers = {"Accept": "application/json"}
    if session is None:
        session = get_http_session()

    requested_limit = params.get("limit", DOWNLOAD_LIMIT)

    # 1. Initial request to determine total count and pagination type
    response, params = _request_with_outputformat_fallback(
        base_url,
        params=params,
        headers=headers,
        request_timeout=request_timeout,
        session=session,
    )
    data = _parse_feature_collection_response(
        response,
        base_url=base_url,
        params=params,
        request_timeout=request_timeout,
    )

    all_features = list(data.get("features", []))
    total_matched = data.get("numberMatched")
    number_returned = data.get("numberReturned", len(data.get("features", [])))
    # Use the actual returned page size as effective step for pagination when the
    # server silently enforces a lower max feature count than the requested limit.
    if number_returned and number_returned > 0:
        effective_limit = number_returned
    else:
        effective_limit = requested_limit

    # Check for 'next' link for cursor-based fallback
    next_link = _next_link(data)

    # 2. Parallel Path: If we know the total and it's more than one page
    if total_matched and total_matched > number_returned and max_pages > 0:
        LOGGER.info(
            f"Total features: {total_matched}. Switching to parallel offset-based retrieval."
        )

        # Calculate offsets
        offsets = list(range(number_returned, total_matched, effective_limit))
        # Limit offsets by max_pages only when finite
        if isinstance(max_pages, (int, float)) and math.isfinite(max_pages):
            offsets = offsets[: int(max_pages)]

        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            future_to_offset = {}
            for offset in offsets:
                local_params = params.copy()
                local_params["startIndex"] = offset
                local_params["limit"] = effective_limit
                future_to_offset[
                    executor.submit(
                        _request_with_outputformat_fallback,
                        base_url,
                        local_params,
                        headers,
                        request_timeout,
                        session,
                    )
                ] = offset

            pages = {}
            failures = []
            for future in as_completed(future_to_offset):
                offset = future_to_offset[future]
                try:
                    resp, used_params = future.result()
                    page_data = _parse_feature_collection_response(
                        resp,
                        base_url=base_url,
                        params=used_params,
                        request_timeout=request_timeout,
                    )
                    pages[offset] = page_data.get("features", [])
                except Exception as exc:
                    failures.append((offset, exc))

        if failures:
            failures.sort(key=lambda failure: failure[0])
            first_offset, first_exc = failures[0]
            raise RuntimeError(
                f"{len(failures)} of {len(offsets)} pages could not be retrieved "
                f"from {base_url} (first failure at startIndex={first_offset}: "
                f"{first_exc})"
            ) from first_exc
        for offset in sorted(pages):
            all_features.extend(pages[offset])
        return all_features

    # 3. Sequential Path: Fallback for Cursor-based pagination
    elif next_link and max_pages > 0:
        LOGGER.info(
            "Parallel retrieval not possible (no total count). Falling back to sequential cursor pagination."
        )
        url = next_link
        page = 1
        seen_next_urls = set()
        while url and page <= max_pages:
            if url in seen_next_urls:
                LOGGER.warning(
                    "Detected cyclic 'next' pagination URL. Stopping sequential pagination."
                )
                break
            seen_next_urls.add(url)
            LOGGER.debug(f"Fetching page {page}: {url}")
            # For next_links, parameters are usually already in the URL
            response = session.get(url, headers=headers, timeout=request_timeout)
            response.raise_for_status()
            data = _parse_feature_collection_response(
                response,
                base_url=url,
                params={},
                request_timeout=request_timeout,
            )

            all_features.extend(data.get("features", []))

            url = _next_link(data)
            page += 1

    return all_features


def get_collection(
    url,
    params=None,
    max_pages=math.inf,
    max_workers=None,
    request_timeout=DEFAULT_REQUEST_TIMEOUT,
    session: Session | None = None,
):
    """
    Fetches a collection of features from a (paginated) API endpoint (OGC Feature API or WFS).

    This function retrieves a collection of features from a URL that supports
    pagination using a `startIndex` parameter. It iteratively retrieves features in
    chunks of the specified `limit` until no more features are available.

    Args:
        url (str): The base URL of the API endpoint.
        params: parameters for the request

    Returns:
        dict: A dictionary representing the complete GeoJSON feature collection.
            This might be truncated if the total number of features exceeds the
            limitations of the API or server.
    """
    if params is None:
        params = {}
    features = fetch_all_ogc_features(
        base_url=url,
        params=params,
        max_pages=max_pages,
        max_workers=max_workers,
        request_timeout=request_timeout,
        session=session,
    )
    return make_feature_collection(features)


def _is_wfs_request(params: dict) -> bool:
    return any(
        str(key).lower() == "service" and str(value).upper() == "WFS"
        for key, value in params.items()
    )


def _with_bbox_filter(params: dict, geometry, crs) -> dict:
    """Return a copy of ``params`` filtered on the bounding box of ``geometry``.

    WFS 2.0 (KVP) expects the CRS as fifth value of ``BBOX`` and ignores the
    OGC API Features parameter ``bbox-crs``; without it the server reads the
    coordinates in its default CRS and returns no (or the wrong) features.
    """
    local_params = params.copy()
    bbox = get_bbox(geometry)
    crs_uri = from_crs(crs)
    if _is_wfs_request(local_params):
        local_params["BBOX"] = f"{bbox},{crs_uri}"
    else:
        local_params["bbox"] = bbox
        local_params["bbox-crs"] = crs_uri
    return local_params


def get_collection_by_partition(
    url,
    params,
    geometry,
    partition=1000,
    crs=None,
    max_workers=None,
    max_pages=math.inf,
    request_timeout=DEFAULT_REQUEST_TIMEOUT,
    session: Session | None = None,
):
    """
    Retrieves a collection of geographic data by partitioning the input geometry.

    This function parallelizes data retrieval by splitting the geometry into
    smaller parts and fetching each partition concurrently using threads.

    Parameters
    ----------
    url : str
        The base URL for the OGC API Features data source.
    params : dict
        The query parameters for the API request.
    geometry : object
        The geometric area (Shapely object) to partition and retrieve data for.
        If None or empty, retrieves data for the entire area.
    partition : int, optional
        Grid cell size (m) used to split the geometry into separate requests.
        Default is 1000. If less than 1, no partitioning is performed.
    crs : str
        The coordinate reference system of the geometry and the request
        (required, despite the None default).
    max_workers : int, optional
        The maximum number of concurrent threads to use for parallel requests.
        Default is None.
    max_pages : int, optional
        Maximum number of pages fetched per partition. Default: no limit.
    request_timeout : float, optional
        Timeout (s) per HTTP request.
    session : requests.Session, optional
        Session to reuse for the requests.

    Returns
    -------
    dict
        A GeoJSON-like collection of geographic data containing merged features
        from all partitions.
    """

    crs = require_crs(crs)
    crs = to_crs(crs)
    collection = {}

    if geometry is None or geometry.is_empty:
        return get_collection(
            url=url,
            params=params,
            max_pages=max_pages,
            max_workers=max_workers,
            request_timeout=request_timeout,
            session=session,
        )

    if partition < 1:
        local_params = _with_bbox_filter(params, geometry, crs)
        return get_collection(
            url=url,
            params=local_params,
            max_pages=max_pages,
            max_workers=max_workers,
            request_timeout=request_timeout,
            session=session,
        )

    # Prepare partitions
    geoms = get_partitions(geometry, partition)
    features_list = []

    # Use ThreadPoolExecutor for parallel I/O-bound API requests
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_geom = {}

        for g in geoms:
            # Create a shallow copy of params to avoid race conditions
            thread_params = _with_bbox_filter(params, g, crs)

            # Submit the request to the thread pool
            future = executor.submit(
                get_collection,
                url=url,
                params=thread_params,
                max_pages=max_pages,
                max_workers=max_workers,
                request_timeout=request_timeout,
                session=session,
            )
            future_to_geom[future] = g

        # Collect results as they complete
        for future in as_completed(future_to_geom):
            try:
                coll = future.result()
                if coll and "features" in coll:
                    # If this is the first valid response, use it as the template for the collection
                    if not collection:
                        collection = dict(coll)
                        collection["features"] = []

                    features_list.extend(coll["features"])
            except Exception as exc:
                log.error(
                    f"Partition request for {future_to_geom[future].bounds} "
                    f"generated an exception: {exc}"
                )
                raise

    # Re-attach all collected features to the template
    if collection:
        unique_features = deduplicate_features(features_list)
        collection["features"] = unique_features
    # TODO; only return features that intersect with the 'geometry'?

    return collection


def deduplicate_features(features):
    """
    Removes duplicate features using ID or a content-based hash as fallback.

    Parameters
    ----------
    features : list
        List of GeoJSON-like feature dictionaries.

    Returns
    -------
    list
        Deduplicated list of features.
    """
    seen_hashes = set()
    unique_features = []

    for feat in features:
        # 1. Try to get the official ID
        feat_id = feat.get("id")

        # 2. If no ID, create a hash of the content
        if feat_id is None:
            # We use a stable JSON string to represent the feature content
            content = json.dumps(
                {"g": feat.get("geometry"), "p": feat.get("properties")}, sort_keys=True
            )
            feat_id = hashlib.md5(content.encode()).hexdigest()

        if feat_id not in seen_hashes:
            unique_features.append(feat)
            seen_hashes.add(feat_id)

    return unique_features
