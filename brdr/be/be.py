from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from typing import Optional

import requests

from brdr.be.constants import BE_CADASTRAL_ARCGIS_LAYER_URL
from brdr.be.constants import BE_CADASTRAL_CONNECT_TIMEOUT
from brdr.be.constants import BE_CADASTRAL_WFS_URL
from brdr.be.constants import BE_DEFAULT_CRS
from brdr.be.constants import BE_SUPPORTED_CRS
from brdr.be.enums import VRBGType
from brdr.constants import (
    DATE_FORMAT,
    VERSION_DATE,
    DOWNLOAD_LIMIT,
)
from brdr.geometry.convert import from_crs, to_crs
from brdr.geometry.shapes import get_bbox, get_partitions
from brdr.loader import ExtentReferenceLoader
from brdr.utils.http import DEFAULT_REQUEST_TIMEOUT
from brdr.utils.http import ReferenceServiceUnavailableError
from brdr.utils.http import deduplicate_features
from brdr.utils.http import get_collection_by_partition

# Name of the data source, used in error messages.
BE_CADASTRAL_SOURCE = "the Belgian cadastral parcels (FOD Financiën)"
# Page size used when the ArcGIS layer does not report its maxRecordCount.
_ARCGIS_FALLBACK_PAGE_SIZE = 2000


class _BadServiceResponse(Exception):
    """The service answered, but not with what was asked for (not JSON, not the
    expected structure, or an error object). Only raised while parsing a response,
    so that a `ValueError` from user input or from a bug is not reported as an
    unavailable service."""


# Errors that mean the cadastral service did not deliver usable data. Plain
# `ValueError`/`RuntimeError` are deliberately not in it: they also come from
# invalid user input or from bugs, and must not be reported as "service
# unavailable".
_SERVICE_ERRORS = (requests.RequestException, OSError, _BadServiceResponse)
# The WFS download goes through the generic paging helpers, which raise a
# `RuntimeError` (as does GDAL/pyogrio, when a response is not GML) for a bad page.
_WFS_DOWNLOAD_ERRORS = _SERVICE_ERRORS + (RuntimeError,)


def _json_object(response, what: str) -> dict:
    """The JSON object of a response; a `_BadServiceResponse` if it is not one or
    if it is an ArcGIS error object (ArcGIS reports errors with HTTP 200)."""
    try:
        data = response.json()
    except ValueError as exc:
        raise _BadServiceResponse(f"the response is not valid JSON: {exc}") from exc
    if not isinstance(data, dict):
        raise _BadServiceResponse(f"the response is not {what}")
    if "error" in data:
        raise _BadServiceResponse(f"the service returned an error: {data['error']}")
    return data


def _timeout(request_timeout):
    """(connect, read) timeout: a short connect timeout, so an unreachable
    service is reported quickly, and the caller's read timeout."""
    return (min(BE_CADASTRAL_CONNECT_TIMEOUT, request_timeout), request_timeout)


def _unavailable(url: str, exc: BaseException) -> ReferenceServiceUnavailableError:
    reason = str(exc) or type(exc).__name__
    return ReferenceServiceUnavailableError(BE_CADASTRAL_SOURCE, url, reason)


def check_be_cadastral_service(
    service: str = "arcgis", request_timeout: float = 30
) -> dict:
    """
    Check that the Belgian cadastral parcel service answers.

    Sends one light request (ArcGIS layer metadata or WFS GetCapabilities)
    to the endpoint configured in `brdr.be.constants`, without retries.

    Parameters
    ----------
    service : {"arcgis", "wfs"}, optional
        Backend to check. Defaults to `"arcgis"`.
    request_timeout : float, optional
        Read timeout in seconds. The connect timeout is
        `BE_CADASTRAL_CONNECT_TIMEOUT` (10 s). Defaults to 30.

    Returns
    -------
    dict
        For `"arcgis"`, the layer metadata (it holds `maxRecordCount`);
        for `"wfs"`, an empty dict.

    Raises
    ------
    ReferenceServiceUnavailableError
        If the service cannot be reached, times out, returns an HTTP error or
        returns something other than the expected metadata.
    """
    if service == "wfs":
        url = BE_CADASTRAL_WFS_URL
        params = {"SERVICE": "WFS", "REQUEST": "GetCapabilities"}
    else:
        url = BE_CADASTRAL_ARCGIS_LAYER_URL
        params = {"f": "pjson"}
    try:
        response = requests.get(url, params=params, timeout=_timeout(request_timeout))
        response.raise_for_status()
        if service == "wfs":
            if b"WFS_Capabilities" not in response.content:
                raise _BadServiceResponse(
                    "the response is not a WFS capabilities document"
                )
            return {}
        return _json_object(response, "ArcGIS layer metadata")
    except _SERVICE_ERRORS as exc:
        raise _unavailable(url, exc) from exc


# Example request:
# <BE_CADASTRAL_WFS_URL>SERVICE=WFS&REQUEST=GetFeature&VERSION=2.0.0&TYPENAMES=CL:Cadastral_parcel&SRSNAME=urn:ogc:def:crs:EPSG::3812&BBOX=673571.04,670958.87,674256.50,671696.05,urn:ogc:def:crs:EPSG::3812
def get_collection_cadastral(
    geometry,
    crs=BE_DEFAULT_CRS,
    partition=1000,
    request_timeout: float = DEFAULT_REQUEST_TIMEOUT,
):
    """
    Retrieve cadastral parcels from the WFS 2.0.0 endpoint.

    Raises
    ------
    ReferenceServiceUnavailableError
        If the service is unavailable or returns unusable data.
    """
    crs = to_crs(crs)
    name_reference_id = "CaPaKey"
    url = BE_CADASTRAL_WFS_URL
    check_be_cadastral_service("wfs", request_timeout=min(request_timeout, 30))

    params = {
        "SERVICE": "WFS",
        "REQUEST": "GetFeature",
        "VERSION": "2.0.0",
        "TYPENAMES": "CL:Cadastral_parcel",
        "SRSNAME": from_crs(crs),
        "limit": DOWNLOAD_LIMIT,
        # "outputFormat": "application/json" #not available in json for this WFS, only returning XML/GML
    }
    try:
        collection = get_collection_by_partition(
            url=url,
            params=params,
            geometry=geometry,
            partition=partition,
            crs=crs,
            request_timeout=_timeout(request_timeout),
        )
    except ReferenceServiceUnavailableError:
        raise
    except _WFS_DOWNLOAD_ERRORS as exc:
        raise _unavailable(url, exc) from exc
    return collection, name_reference_id


def _safe_get_arcgis_max_record_count(
    url: str, fallback: int = _ARCGIS_FALLBACK_PAGE_SIZE
) -> int:
    """
    Read maxRecordCount from an ArcGIS layer metadata endpoint.
    Falls back to a conservative value when unavailable.
    """
    try:
        response = requests.get(
            url, params={"f": "pjson"}, timeout=_timeout(DEFAULT_REQUEST_TIMEOUT)
        )
        response.raise_for_status()
        return _max_record_count(response.json(), fallback)
    except Exception:
        return fallback


def _max_record_count(metadata, fallback: int = _ARCGIS_FALLBACK_PAGE_SIZE) -> int:
    try:
        max_record_count = int(metadata.get("maxRecordCount", fallback))
    except (AttributeError, TypeError, ValueError):
        return fallback
    return max_record_count if max_record_count > 0 else fallback


def _fetch_arcgis_partition_features(
    url: str, bbox: str, wkid: int, page_size: int, request_timeout
):
    """
    Fetch all features for one bbox partition from ArcGIS REST /query endpoint.
    """
    features = []
    offset = 0
    previous_page_signature = None
    while True:
        params = {
            "where": "1=1",
            "geometry": bbox,
            "geometryType": "esriGeometryEnvelope",
            "spatialRel": "esriSpatialRelIntersects",
            "inSR": wkid,
            "outSR": wkid,
            "outFields": "*",
            "returnGeometry": "true",
            "resultRecordCount": page_size,
            "resultOffset": offset,
            "f": "geojson",
        }
        response = requests.get(url, params=params, timeout=request_timeout)
        response.raise_for_status()
        data = _json_object(response, "a GeoJSON FeatureCollection")
        page_features = data.get("features", [])
        if not page_features:
            break

        features.extend(page_features)

        # Some services ignore offset and keep returning the same page; guard against loops.
        page_signature = tuple(
            f.get("id", f.get("properties", {}).get("OBJECTID")) for f in page_features
        )
        if page_signature == previous_page_signature:
            break
        previous_page_signature = page_signature

        exceeded = bool(data.get("exceededTransferLimit", False))
        if not exceeded and len(page_features) < page_size:
            break
        offset += len(page_features)

    return features


def get_collection_cadastral_arcgis(
    geometry,
    crs="EPSG:3812",
    partition=1000,
    max_workers: Optional[int] = None,
    request_timeout: int = 60,
):
    """
    Retrieve cadastral parcels using ArcGIS REST /query with automatic page-size detection.

    The service is checked first (`check_be_cadastral_service`), so an
    unavailable service is reported within about
    `BE_CADASTRAL_CONNECT_TIMEOUT` seconds instead of after the full read
    timeout of every request.

    Raises
    ------
    ReferenceServiceUnavailableError
        If the service is unavailable or returns unusable data.
    """
    crs = to_crs(crs)
    name_reference_id = "CaPaKey"
    wkid = crs.to_epsg() or 3812
    url = f"{BE_CADASTRAL_ARCGIS_LAYER_URL}/query"

    if geometry is None or geometry.is_empty:
        return {"type": "FeatureCollection", "features": []}, name_reference_id

    metadata = check_be_cadastral_service(
        "arcgis", request_timeout=min(request_timeout, 30)
    )
    page_size = _max_record_count(metadata)

    if partition < 1:
        geoms = [geometry]
    else:
        geoms = get_partitions(geometry, partition)

    all_features = []
    try:
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = {
                executor.submit(
                    _fetch_arcgis_partition_features,
                    url,
                    get_bbox(g),
                    wkid,
                    page_size,
                    _timeout(request_timeout),
                ): g
                for g in geoms
            }
            for future in as_completed(futures):
                all_features.extend(future.result())
    except _SERVICE_ERRORS as exc:
        raise _unavailable(url, exc) from exc

    return {
        "type": "FeatureCollection",
        "features": deduplicate_features(all_features),
    }, name_reference_id


class BeCadastralParcelLoader(ExtentReferenceLoader):
    """
    Reference loader for Belgian cadastral parcels.

    This loader retrieves parcel geometries that intersect the buffered thematic
    extent and exposes them as a standard `AlignerFeatureCollection`.

    Two backends are supported:
    - `arcgis` (default): ArcGIS REST query endpoint with automatic server page-size detection.
    - `wfs`: WFS 2.0.0 endpoint using the generic OGC partition/pagination flow.

    Both use the FOD Financiën endpoint configured in
    `brdr.be.constants.BE_CADASTRAL_BASE_URL`.

    Notes
    -----
    - Only Belgian CRS definitions listed in `BE_SUPPORTED_CRS` are supported.
    - Spatial partitioning is applied to keep requests bounded and improve throughput.
    - Availability: the FOD Financiën service moved in 2026 and has been
      intermittently unavailable since (issue #372). Before downloading, the
      loader checks that the service answers; if it does not, loading the
      reference data raises `brdr.utils.http.ReferenceServiceUnavailableError`
      (a `ConnectionError`) naming the endpoint, within about
      `BE_CADASTRAL_CONNECT_TIMEOUT` (10) seconds when it cannot be reached.
    """

    def __init__(
        self,
        aligner,
        partition: int = 1000,
        service: str = "arcgis",
        max_workers: Optional[int] = None,
        request_timeout: int = 60,
    ):
        """
        Initialize a Belgian cadastral parcel loader.

        Parameters
        ----------
        aligner : Aligner
            Aligner instance containing thematic data and CRS context.
        partition : int, optional
            Grid size parameter used to partition the thematic union extent into
            smaller request windows. Use values < 1 to disable partitioning.
        service : {"arcgis", "wfs"}, optional
            Backend service type used to retrieve parcels.
            Defaults to `"arcgis"`.
        max_workers : int, optional
            Maximum number of worker threads used for partition requests in ArcGIS mode.
            Defaults to `None` (executor default).
        request_timeout : int, optional
            HTTP read timeout in seconds for the download requests (both
            backends). Connecting is limited to `BE_CADASTRAL_CONNECT_TIMEOUT`
            seconds. Defaults to 60.

        Raises
        ------
        ValueError
            If the aligner CRS is not supported or `service` is invalid.

        Notes
        -----
        `aligner.load_reference_data(loader)` raises
        `ReferenceServiceUnavailableError` when the cadastral service is
        unavailable.
        """
        super().__init__(aligner, partition=partition, request_timeout=request_timeout)
        if self.aligner.crs not in (to_crs(element) for element in BE_SUPPORTED_CRS):
            raise ValueError(
                f"BeCadastralParcelLoader only supports alignment in CRS '{BE_SUPPORTED_CRS}' while CRS '{self.aligner.crs}' is used"
            )
        self.service = service.lower()
        if self.service not in {"arcgis", "wfs"}:
            raise ValueError("service must be 'arcgis' or 'wfs'")
        self.max_workers = max_workers
        self.data_dict_source["source"] = "Kadaster"
        # self.versiondate_info = {"name": "LastUpdDTS", "format": DATE_FORMAT}

    def _download(self, search_area):
        """
        Fetch the parcels within the search area (the thematic union buffered
        with `MAX_REFERENCE_BUFFER`) from the configured backend.
        """
        if self.service == "arcgis":
            collection, id_property = get_collection_cadastral_arcgis(
                geometry=search_area,
                crs=self.aligner.crs,
                partition=self.part,
                max_workers=self.max_workers,
                request_timeout=self.request_timeout,
            )
        else:
            collection, id_property = get_collection_cadastral(
                geometry=search_area,
                crs=self.aligner.crs,
                partition=self.part,
                request_timeout=self.request_timeout,
            )
        self.id_property = id_property
        self.data_dict_source[VERSION_DATE] = datetime.now().strftime(DATE_FORMAT)
        self.aligner.logger.feedback_info(
            f"Cadaster downloaded (service={self.service})"
        )
        return collection


def get_collection_vrbg(
    geometry,
    collection: str,
    crs="EPSG:3812",
    partition=1000,
    limit: int = DOWNLOAD_LIMIT,
    max_workers: Optional[int] = None,
    max_pages=float("inf"),
    request_timeout: int = 60,
):
    """
    Retrieve administrative boundaries from the VRBG OGC API Features service.
    """
    crs = to_crs(crs)
    url = (
        "https://geo.api.vlaanderen.be/VRBG/ogc/features/v1/"
        f"collections/{collection}/items"
    )
    params = {
        "f": "json",
        "crs": from_crs(crs),
        "limit": limit,
    }
    return get_collection_by_partition(
        url=url,
        params=params,
        geometry=geometry,
        partition=partition,
        crs=crs,
        max_workers=max_workers,
        max_pages=max_pages,
        request_timeout=request_timeout,
    )


class BeAdministrativeBoundaryLoader(ExtentReferenceLoader):
    """
    Reference loader for Belgian administrative boundaries (VRBG).

    Data is fetched from the Vlaanderen OGC API Features endpoint and clipped by
    the buffered thematic extent through BBOX partition requests.
    """

    def __init__(
        self,
        aligner,
        collection: str | VRBGType,
        id_property: str = "OIDN",
        partition: int = 1000,
        limit: int = DOWNLOAD_LIMIT,
        max_workers: Optional[int] = None,
        max_pages=float("inf"),
        request_timeout: int = 60,
    ):
        """
        Initialize a VRBG administrative boundary loader.

        Parameters
        ----------
        aligner : Aligner
            Aligner instance containing thematic data and CRS context.
        collection : str | VRBGType
            VRBG collection identifier from `/collections` (for example a boundary layer),
            or a `VRBGType` enum value.
        id_property : str, optional
            Feature property used as unique identifier. Defaults to `"OIDN"`.
        partition : int, optional
            Grid size parameter used to partition the thematic extent.
        limit : int, optional
            Requested number of features per request page.
        max_workers : int, optional
            Maximum number of concurrent workers for partition requests.
        max_pages : int or float, optional
            Maximum number of pages per partition. Defaults to unlimited.
        request_timeout : int, optional
            HTTP request timeout in seconds. Defaults to 60.

        Raises
        ------
        ValueError
            If the aligner CRS is not supported.
        """
        super().__init__(aligner, partition=partition, request_timeout=request_timeout)
        if self.aligner.crs not in (to_crs(element) for element in BE_SUPPORTED_CRS):
            raise ValueError(
                f"BeAdministrativeBoundaryLoader only supports alignment in CRS '{BE_SUPPORTED_CRS}' while CRS '{self.aligner.crs}' is used"
            )
        self.collection = (
            collection.value if isinstance(collection, VRBGType) else collection
        )
        self.id_property = id_property
        self.limit = limit
        self.max_workers = max_workers
        self.max_pages = max_pages
        self.data_dict_source["source"] = "VRBG"
        self.data_dict_source["source_url"] = (
            "https://geo.api.vlaanderen.be/VRBG/ogc/features/v1"
        )

    def _download(self, search_area):
        """Fetch the administrative boundaries within the search area."""
        collection = get_collection_vrbg(
            geometry=search_area,
            collection=self.collection,
            crs=self.aligner.crs,
            partition=self.partition,
            limit=self.limit,
            max_workers=self.max_workers,
            max_pages=self.max_pages,
            request_timeout=self.request_timeout,
        )
        self.data_dict_source[VERSION_DATE] = datetime.now().strftime(DATE_FORMAT)
        self.aligner.logger.feedback_info(
            f"VRBG boundaries downloaded (collection={self.collection})"
        )
        return collection
