import hashlib
import json
import logging
import math
import os.path
import tempfile
import uuid
import warnings
import weakref
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, date
from decimal import Decimal

import geopandas as gpd
import numpy as np
import requests
from geojson import Feature
from geojson import FeatureCollection
from geojson import GeometryCollection as GeoJSONGeometryCollection
from geojson import LineString as GeoJSONLineString
from geojson import MultiLineString as GeoJSONMultiLineString
from geojson import MultiPoint as GeoJSONMultiPoint
from geojson import MultiPolygon as GeoJSONMultiPolygon
from geojson import Point as GeoJSONPoint
from geojson import Polygon as GeoJSONPolygon
from pyproj import CRS
from requests import Session
from requests.adapters import HTTPAdapter
from shapely import GeometryCollection
from shapely import make_valid
from shapely import node
from shapely import polygonize
from shapely.geometry import shape
from shapely.geometry.base import BaseGeometry
from shapely.geometry.polygon import Polygon
from urllib3.util.retry import Retry

from brdr.geometry_utils import require_crs
from brdr.constants import AREA_ATTRIBUTE
from brdr.constants import DOWNLOAD_LIMIT
from brdr.constants import PERIMETER_ATTRIBUTE
from brdr.constants import SHAPE_INDEX_ATTRIBUTE
from brdr.constants import STABILITY
from brdr.constants import ZERO_STREAK
from brdr.enums import DiffMetric
from brdr.geometry_utils import (
    buffer_neg,
    gml_response_to_geojson,
    total_vertex_distance,
)
from brdr.geometry_utils import buffer_pos
from brdr.geometry_utils import from_crs
from brdr.geometry_utils import geodataframe_to_geojson
from brdr.geometry_utils import get_bbox
from brdr.geometry_utils import get_partitions
from brdr.geometry_utils import get_shape_index
from brdr.geometry_utils import normalize_geometry
from brdr.geometry_utils import safe_difference
from brdr.geometry_utils import safe_intersection
from brdr.geometry_utils import ensure_valid_output, safe_unary_union
from brdr.geometry_utils import LocalClipper
from brdr.geometry_utils import to_crs
from brdr.logger import LOGGER
from brdr.typings import ProcessResult

DEFAULT_REQUEST_TIMEOUT = 60
_HTTP_SESSION: Session | None = None


class MissingIdError(KeyError, ValueError):
    """The input has no (or not the given) feature identifier.

    A KeyError for backwards compatibility and a ValueError because it is an
    input problem; the message is shown as is (KeyError would quote it).
    """

    def __str__(self) -> str:
        return str(self.args[0]) if self.args else ""


def get_http_session() -> Session:
    """
    Return a shared HTTP session with connection pooling and retries.
    """
    global _HTTP_SESSION
    if _HTTP_SESSION is None:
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


def get_geojsons_from_process_results(
    process_results: dict[str | int, dict[float, ProcessResult]],
    crs: CRS,
    id_field: str,
    series_prop_dict: dict[str | int, dict[float, str | int]] = None,
    geom_attributes=True,
):
    """
    Convert a series of process results to a GeoJSON feature collection.

    Args:
        process_results (dict): Dictionary containing process results.
        crs (str): Coordinate reference system.
        id_field (str): Field name for the ID.
        series_prop_dict (dict, optional): Dictionary containing series properties.
        geom_attributes (bool, optional): Whether to include geometry attributes.

    Returns:
        dict: Dictionary of GeoJSON feature collections.
    """
    features_list_dict = {}

    for theme_id, results_dict in process_results.items():

        prop_dict = dict(series_prop_dict or {}).get(theme_id, {})
        for relevant_distance, process_result in results_dict.items():
            properties = prop_dict.get(relevant_distance, {})
            properties[id_field] = theme_id
            properties.update(process_result["properties"])
            for results_type, value in process_result.items():
                if not isinstance(value, BaseGeometry):
                    continue
                if results_type not in features_list_dict:
                    features_list_dict[results_type] = []

                try:
                    feature = _feature_from_geom(
                        value, theme_id, properties, geom_attributes
                    )
                except ValueError as error:
                    LOGGER.error(
                        "Feature %r has an unrepairable geometry during GeoJSON result export (%s); exporting an empty geometry (%s).",
                        theme_id,
                        results_type,
                        error,
                    )
                    feature = _feature_from_geom(
                        _empty_geometry_like(value),
                        theme_id,
                        properties,
                        geom_attributes,
                    )
                features_list_dict[results_type].append(feature)

    if crs is None:
        # No CRS known: write plain FeatureCollections without a crs member.
        return {
            result_type: FeatureCollection(features)
            for result_type, features in features_list_dict.items()
        }
    crs_geojson = {"type": "name", "properties": {"name": from_crs(crs)}}
    geojsons = {
        result_type: FeatureCollection(features, crs=crs_geojson)
        for result_type, features in features_list_dict.items()
    }
    return geojsons


def _flatten_dict(input_dict: dict, parent_key: str = "", sep: str = "__") -> dict:
    flat = {}
    for key, value in (input_dict or {}).items():
        new_key = f"{parent_key}{sep}{key}" if parent_key else str(key)
        if isinstance(value, dict):
            flat.update(_flatten_dict(value, parent_key=new_key, sep=sep))
        else:
            flat[new_key] = value
    return flat


def _empty_geometry_like(geometry: BaseGeometry) -> BaseGeometry:
    """Create a valid empty geometry with the same type where possible."""
    try:
        return type(geometry)()
    except Exception:
        return GeometryCollection()


def get_geodataframe_from_process_results(
    process_results: dict[str | int, dict[float, ProcessResult]],
    crs: CRS,
    id_field: str,
    series_prop_dict: dict[str | int, dict[float, dict]] = None,
    preferred_geometry_column: str = "result",
) -> gpd.GeoDataFrame:
    """
    Convert nested process results to a flat GeoDataFrame.

    Each row represents one (theme_id, relevant_distance) result and includes:
    - id field
    - relevant_distance
    - geometry columns (result, result_diff, ...)
    - flattened dict columns (e.g. properties__score, metadata__actuation__id, ...)
    """
    rows = []

    for theme_id, results_dict in (process_results or {}).items():
        prop_dict = dict(series_prop_dict or {}).get(theme_id, {})
        for relevant_distance, process_result in (results_dict or {}).items():
            if process_result is None:
                continue

            row = {
                id_field: theme_id,
                "relevant_distance": relevant_distance,
            }

            extra_props = prop_dict.get(relevant_distance, {})
            if isinstance(extra_props, dict):
                row.update(_flatten_dict(extra_props))

            try:
                for key, value in process_result.items():
                    if isinstance(value, BaseGeometry):
                        row[key] = normalize_geometry(
                            value,
                            feature_id=theme_id,
                            context=f"GeoDataFrame export ({key})",
                        )
                    elif isinstance(value, dict):
                        row.update(_flatten_dict(value, parent_key=key))
                    elif isinstance(value, list):
                        row[key] = json.dumps(
                            value,
                            ensure_ascii=False,
                            default=geojson_serializor,
                        )
                    else:
                        row[key] = value
            except ValueError as error:
                LOGGER.error(
                    "Feature %r at distance %s has an unrepairable geometry during GeoDataFrame export; exporting empty geometry value(s) (%s).",
                    theme_id,
                    relevant_distance,
                    error,
                )
                for key, value in process_result.items():
                    if isinstance(value, BaseGeometry):
                        row[key] = _empty_geometry_like(value)

            rows.append(row)

    if not rows:
        return gpd.GeoDataFrame(columns=[id_field, "relevant_distance"], crs=crs)

    geometry_columns = [
        col
        for col in rows[0].keys()
        if any(isinstance(r.get(col), BaseGeometry) for r in rows)
    ]

    geometry_column = None
    if preferred_geometry_column in geometry_columns:
        geometry_column = preferred_geometry_column
    elif geometry_columns:
        geometry_column = geometry_columns[0]

    if geometry_column is None:
        return gpd.GeoDataFrame(rows, crs=crs)
    return gpd.GeoDataFrame(rows, geometry=geometry_column, crs=crs)


def deep_merge(dict_a, dict_b):
    for key, value in dict_b.items():
        if key in dict_a and isinstance(dict_a[key], dict) and isinstance(value, dict):
            deep_merge(dict_a[key], value)
        else:
            dict_a[key] = value
    return dict_a


def _feature_from_geom(
    geom: BaseGeometry,
    feature_id: str | int,
    properties: dict = None,
    geom_attributes=True,
) -> Feature:
    """
    Convert a geometry to a GeoJSON feature.

    Args:
        geom (BaseGeometry): The geometry to convert.
        feature_id: a (unique) id for the feature
        properties (dict, optional): The properties to include in the feature.
        geom_attributes (bool, optional): Whether to include geometry attributes.

    Returns:
        Feature: The GeoJSON feature.
    """
    geom = normalize_geometry(
        geom,
        feature_id=feature_id,
        context="GeoJSON export",
    )
    properties = dict(properties or {})
    if geom_attributes:
        area = geom.area
        perimeter = geom.length
        properties[AREA_ATTRIBUTE] = area
        properties[PERIMETER_ATTRIBUTE] = perimeter
        properties[SHAPE_INDEX_ATTRIBUTE] = get_shape_index(area, perimeter)
    return Feature(
        geometry=_geojson_geometry_from_shapely(geom),
        id=feature_id,
        properties=properties,
    )


def _geojson_geometry_from_shapely(geom: BaseGeometry):
    """Convert Shapely geometry without geojson's default six-decimal rounding."""
    geometry_interface = geom.__geo_interface__
    geometry_type = geometry_interface["type"]
    if geometry_type == "GeometryCollection":
        return GeoJSONGeometryCollection(
            geometries=[_geojson_geometry_from_shapely(part) for part in geom.geoms]
        )

    geometry_class_by_type = {
        "Point": GeoJSONPoint,
        "MultiPoint": GeoJSONMultiPoint,
        "LineString": GeoJSONLineString,
        "MultiLineString": GeoJSONMultiLineString,
        "Polygon": GeoJSONPolygon,
        "MultiPolygon": GeoJSONMultiPolygon,
    }
    geometry_class = geometry_class_by_type.get(geometry_type)
    if geometry_class is None:
        raise TypeError(f"Unsupported GeoJSON geometry type: {geometry_type}")
    return geometry_class(
        coordinates=geometry_interface["coordinates"],
        precision=17,
    )


def write_featurecollection_to_geopackage(
    output_path, featurecollection, layer_name="resulting_layer"
):
    # 1. Change to GeoDataFrame
    crs_name = featurecollection.get("crs", {}).get("properties", {}).get("name")
    if featurecollection.get("features"):
        gdf = gpd.GeoDataFrame.from_features(featurecollection, crs=crs_name)
    else:
        # Without features geopandas creates no geometry column (and, depending
        # on the version, fails on it): write an empty layer with one.
        gdf = gpd.GeoDataFrame(geometry=gpd.GeoSeries([], crs=crs_name), crs=crs_name)

    if "geometry" in gdf.columns:
        id_field = next(
            (field for field in ("id", "gid") if field in gdf.columns), None
        )
        valid_rows = []
        for index, geometry in enumerate(gdf.geometry):
            feature_id = gdf.iloc[index][id_field] if id_field else index
            if geometry is None:
                valid_rows.append(index)
                continue
            try:
                gdf.iat[index, gdf.columns.get_loc(gdf.geometry.name)] = (
                    normalize_geometry(
                        geometry,
                        feature_id=feature_id,
                        context="GeoPackage export",
                    )
                )
                valid_rows.append(index)
            except ValueError as error:
                LOGGER.error(
                    "Feature %r has an unrepairable geometry during GeoPackage export; exporting an empty geometry (%s).",
                    feature_id,
                    error,
                )
                gdf.iat[index, gdf.columns.get_loc(gdf.geometry.name)] = (
                    _empty_geometry_like(geometry)
                )
                valid_rows.append(index)
        gdf = gdf.iloc[valid_rows].copy()

    # 2. Set CRS
    if gdf.crs is None:
        LOGGER.warning(
            "FeatureCollection has no 'crs' member: GeoPackage is written without CRS."
        )

    # 3. serialize dicts and lists to string
    for col in gdf.columns:
        if col == "geometry":
            continue

        sample = gdf[col].dropna().iloc[0] if not gdf[col].dropna().empty else None
        if isinstance(sample, (dict, list)):
            gdf[col] = gdf[col].apply(
                lambda x: json.dumps(x, ensure_ascii=False) if x is not None else None
            )

    # Write to geopackage
    folder = os.path.dirname(output_path)
    if folder and not os.path.exists(folder):
        os.makedirs(folder, exist_ok=True)
    gdf.to_file(
        output_path,
        driver="GPKG",
        layer=layer_name,
        # mode="a",
        engine="pyogrio",
        # ,overwrite_layer=True
    )


def geojson_serializor(obj):
    if isinstance(obj, (datetime, date)):
        return obj.isoformat()
    if isinstance(obj, Decimal):
        return float(obj)
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def write_featurecollection_to_geojson(output_path, featurecollection):
    features = featurecollection.get("features", [])
    valid_features = []

    for index, feature in enumerate(features):
        geometry = feature.get("geometry")
        if geometry is None:
            valid_features.append(feature)
            continue
        feature_id = feature.get("id")
        if feature_id is None:
            feature_id = feature.get("properties", {}).get("gid", index)
        try:
            shapely_geometry = shape(geometry)
        except Exception as error:
            LOGGER.error(
                "Feature %r has an unreadable geometry during GeoJSON file export; exporting an empty GeometryCollection (%s).",
                feature_id,
                error,
            )
            feature["geometry"] = _geojson_geometry_from_shapely(GeometryCollection())
            valid_features.append(feature)
            continue
        try:
            normalized_geometry = normalize_geometry(
                shapely_geometry,
                feature_id=feature_id,
                context="GeoJSON file export",
            )
        except ValueError as error:
            LOGGER.error(
                "Feature %r has an unrepairable geometry during GeoJSON file export; exporting an empty geometry (%s).",
                feature_id,
                error,
            )
            normalized_geometry = _empty_geometry_like(shapely_geometry)
        feature["geometry"] = _geojson_geometry_from_shapely(normalized_geometry)
        valid_features.append(feature)
    featurecollection["features"] = valid_features
    features = valid_features

    # Determine all columns who need a json.dumps (lists and dicts)
    keys_to_stringify = set()
    if features:
        sample_props = features[0]["properties"]
        for k, v in sample_props.items():
            if isinstance(v, (dict, list)):
                keys_to_stringify.add(k)

    # Serializes these columns
    for feature in features:
        props = feature["properties"]
        for key in keys_to_stringify:
            if props[key] is not None:
                props[key] = json.dumps(props[key], ensure_ascii=False)

    # create/write file
    parent = os.path.dirname(output_path)
    os.makedirs(parent, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as f:
        json.dump(
            featurecollection,
            f,
            indent=2,
            default=geojson_serializor,
            ensure_ascii=False,
        )


def flatten_iter(lst):
    while any(isinstance(i, list) for i in lst):
        lst = [
            item
            for sublist in lst
            for item in (sublist if isinstance(sublist, list) else [sublist])
        ]
    return lst


def polygonize_reference_data(dict_ref):
    """
    Create a new dictionary with non-overlapping polygons based on a reference data dictionary.

    Args:
        dict_ref (dict): Dictionary of reference geometries.

    Returns:
        dict: Dictionary of non-overlapping polygons.
    """
    arr_ref = []
    for key in dict_ref:
        arr_ref.append((make_valid(dict_ref[key])))
    arr_ref = node(GeometryCollection(arr_ref))
    polygonized = polygonize(arr_ref.geoms)
    dict_ref = {}
    i = 0
    for g in polygonized.geoms:
        if str(g.geom_type) in ["Polygon", "MultiPolygon"]:
            i = i + 1
            key = str(i)  # unique keys will be added (reference_id is lost)
            dict_ref[key] = make_valid(g)
        else:
            logging.warning("geom excluded: " + str(g))
    return dict_ref


def coverage_ratio(values, min_val=0, bin_count=10):
    if len(values) == 0:
        return 0.0
    max_val = max(values)
    if max_val <= 0:
        return 0.0
    bin_size = round((max_val - min_val) / bin_count, 2)
    bins = np.arange(min_val, max_val + bin_size, bin_size)

    # Tel hoeveel bins minstens één waarde bevatten
    bin_counts, _ = np.histogram(values, bins)
    filled_bins = np.count_nonzero(bin_counts)

    total_bins = len(bins) - 1  # histogram geeft n-1 bins
    return filled_bins / total_bins


def determine_stability(x, y):
    """
    Determine the stability and indicators ('zero_streaks') based on the derivative of the difference measurement (y) of a xy-plot

    Args:
        x (numpy.ndarray): The x values of the plot: relevant distances
        y (numpy.ndarray): The y values of the plot: difference measurement

    Returns:
        dict: Per relevant distance a dict with `STABILITY` (bool) and
        `ZERO_STREAK` (None, or the streak info whose last item is the
        prediction score).
    """
    derivative = _numerical_derivative(x, y)
    max_zero_streak_score = x[-1] - x[0]
    start_streak = None
    streak = 0
    write_zero_streak = False
    dict_stability = dict()
    for i in range(1, len(x)):
        dict_stability[x[i - 1]] = dict()
        dict_stability[x[i - 1]][STABILITY] = False
        dict_stability[x[i - 1]][ZERO_STREAK] = None
        if round(derivative[i], 2) == 0:  # noqa
            dict_stability[x[i - 1]][STABILITY] = True
            streak = streak + 1
            if start_streak is None:
                start_streak = x[i - 1]
        elif streak != 0:
            write_zero_streak = True
        if start_streak is not None and (write_zero_streak or len(x) - 1 == i):
            end_streak = x[i - 1]
            if derivative[i] == 0:
                end_streak = x[i]
            score_streak = round(
                (end_streak - start_streak) * 100 / max_zero_streak_score, 2
            )
            center_streak = start_streak + (end_streak - start_streak) / 2

            dict_stability[start_streak][ZERO_STREAK] = (
                start_streak,
                end_streak,
                center_streak,
                score_streak,
            )

            streak = 0
            start_streak = None
            write_zero_streak = False
            logging.debug("end_streak")

    return dict_stability


def _numerical_derivative(x, y):
    """
    Calculate the numerical derivative of a graph.

    Parameters:
      x (numpy.ndarray): The x values of the graph.
      y (numpy.ndarray): The y values of the graph.

    Returns:
      numpy.ndarray: The derivative of y with respect to x.
    """

    dx = np.diff(x)
    dy = np.diff(y)
    derivative = dy / dx
    derivative = np.insert(derivative, 0, 0)
    # derivative = np.append(derivative, 0)

    return derivative


DEFAULT_LINE_STABILITY_TOLERANCE = 0.5

# Metrics that are meaningful for line geometries; others (area-based) are
# replaced by LINE_CHANGE_BETWEEN_DISTANCES for lines.
_LINE_METRICS = {
    DiffMetric.LENGTH_CHANGE,
    DiffMetric.LENGTH_PERCENTAGE_CHANGE,
    DiffMetric.LENGTH_ADDED_AND_REMOVED,
    DiffMetric.LENGTH_REMOVED,
    DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES,
}


def _line_change(geom_a, geom_b, tolerance: float) -> float:
    """Length of each line outside the `tolerance` buffer of the other, summed."""
    empty_a = geom_a is None or geom_a.is_empty
    empty_b = geom_b is None or geom_b.is_empty
    if empty_a and empty_b:
        return 0.0
    if empty_a or empty_b:
        return (0.0 if empty_a else geom_a.length) + (0.0 if empty_b else geom_b.length)
    return (
        safe_difference(geom_a, buffer_pos(geom_b, tolerance)).length
        + safe_difference(geom_b, buffer_pos(geom_a, tolerance)).length
    )


def line_change_between_distances(
    dict_processresult: dict[float, ProcessResult],
    tolerance: float = DEFAULT_LINE_STABILITY_TOLERANCE,
) -> dict[float, float]:
    """
    Series of `line_change_series` without the outliers; see there.
    """
    return line_change_series(dict_processresult, tolerance)[0]


def line_change_series(
    dict_processresult: dict[float, ProcessResult],
    tolerance: float = DEFAULT_LINE_STABILITY_TOLERANCE,
) -> tuple[dict[float, float], set[float]]:
    """
    Cumulative change of the result line over increasing relevant distances.

    The network-based alignment of a line gives slightly different geometries
    for every relevant distance (clip points and connectors depend on it), even
    when it follows the same route. Comparing every result with the original
    (with a 1 cm tolerance) therefore hardly ever gives equal values, so few
    stable stretches are found. This measure compares the results with each
    other instead: each result is compared with the first result of the current
    stable stretch (the anchor), as the length of each line outside the
    `tolerance` buffer of the other. While that stays below 0.1 the value stays
    flat; otherwise the change is added and the result becomes the new anchor.
    Comparing with the anchor (not with the previous result) also catches
    gradual drift, e.g. an end point that moves a little with every distance.

    `tolerance` is a distance between geometries, not a step in relevant
    distance: a stretch stays stable for as long as the line stays within
    `tolerance` of its anchor.

    One-off outliers are ignored: a result that deviates from the anchor while
    the result of the next relevant distance is back within `tolerance` of it
    (e.g. a single distance where no network path was found and the input was
    returned) does not end the stretch. Two or more deviating results in a row
    count as a real change. The outliers are returned separately, so they can
    be marked as not stable themselves.

    Returns
    -------
    tuple
        ``(diffs, outliers)``: the cumulative change per relevant distance and
        the set of relevant distances that were ignored as one-off outliers.
    """
    distances = sorted(dict_processresult)
    outliers = set()
    results = [(dict_processresult.get(d) or {}).get("result") for d in distances]
    diffs = {}
    cumulative = 0.0
    anchor = results[0] if results else None
    for i, rel_dist in enumerate(distances):
        if i > 0:
            change = round(_line_change(anchor, results[i], tolerance), 1)
            if change > 0:
                is_outlier = (
                    i + 1 < len(results)
                    and round(_line_change(anchor, results[i + 1], tolerance), 1) == 0
                )
                if is_outlier:
                    outliers.add(rel_dist)
                else:
                    cumulative = round(cumulative + change, 1)
                    anchor = results[i]
        diffs[rel_dist] = cumulative
    return diffs, outliers


def resolve_diff_metric(
    geom_thematic: BaseGeometry, diff_metric: DiffMetric
) -> DiffMetric:
    """
    The metric actually used for `geom_thematic`: lines use
    LINE_CHANGE_BETWEEN_DISTANCES unless a length metric is given, points always
    use TOTAL_DISTANCE, and LINE_CHANGE_BETWEEN_DISTANCES on polygons falls back
    to SYMMETRICAL_AREA_CHANGE.
    """
    if geom_thematic.geom_type in ("LineString", "MultiLineString"):
        if diff_metric not in _LINE_METRICS:
            return DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES
        return diff_metric
    if geom_thematic.geom_type in ("Point", "MultiPoint"):
        return DiffMetric.TOTAL_DISTANCE
    if diff_metric == DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES:
        return DiffMetric.SYMMETRICAL_AREA_CHANGE
    return diff_metric


# (weak reference to the reference union, LocalClipper of its 0.01 m
# buffer): the last one used. One tuple assignment keeps it consistent when
# threads share it; it is dropped when the union is garbage collected.
_REFERENCE_UNION_BUFFER_CACHE = None


def _clear_reference_union_buffer_cache(union_ref):
    global _REFERENCE_UNION_BUFFER_CACHE
    cached = _REFERENCE_UNION_BUFFER_CACHE
    if cached is not None and cached[0] is union_ref:
        _REFERENCE_UNION_BUFFER_CACHE = None


def _buffered_reference_union(reference_union) -> LocalClipper:
    """
    The 0.01 m buffer of a reference union, for `DiffMetric.REFERENCE_USAGE`.

    Computed once per union (by identity) instead of once per feature and
    distance, and cut into local pieces, so that intersecting it with one
    result does not cost time proportional to the whole reference layer.
    """
    global _REFERENCE_UNION_BUFFER_CACHE
    cached = _REFERENCE_UNION_BUFFER_CACHE
    if cached is not None and cached[0]() is reference_union:
        return cached[1]
    clipper = LocalClipper(buffer_pos(reference_union, 0.01))
    union_ref = weakref.ref(reference_union, _clear_reference_union_buffer_cache)
    _REFERENCE_UNION_BUFFER_CACHE = (union_ref, clipper)
    return clipper


def get_geometry_difference_metrics_from_processresults(
    dict_processresult: dict[float, ProcessResult],
    geom_thematic: BaseGeometry,
    reference_union: BaseGeometry,
    diff_metric: DiffMetric = DiffMetric.SYMMETRICAL_AREA_CHANGE,
    line_stability_tolerance: float = DEFAULT_LINE_STABILITY_TOLERANCE,
):
    """
    Calculates the difference metric of one thematic geometry for each
    relevant distance of a series.

    Parameters
    ----------
    dict_processresult : dict
        The `ProcessResult` per relevant distance (a failed result may be None).
    geom_thematic : BaseGeometry
        The original thematic geometry.
    reference_union : BaseGeometry
        Union of the reference geometries (only used for
        `DiffMetric.REFERENCE_USAGE`).
    diff_metric : DiffMetric, default DiffMetric.SYMMETRICAL_AREA_CHANGE
        The metric to use. Lines use `DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES`
        unless a length metric is given; points always use
        `DiffMetric.TOTAL_DISTANCE`.
    line_stability_tolerance : float, default 0.5
        Tolerance (m) for `DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES`.

    Returns
    -------
    dict
        The metric value per relevant distance.
    """
    diff_metric = resolve_diff_metric(geom_thematic, diff_metric)
    if diff_metric == DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES:
        return line_change_between_distances(
            dict_processresult, tolerance=line_stability_tolerance
        )

    diffs = {}
    for rel_dist in dict_processresult:
        processresult = dict_processresult.get(rel_dist) or {}
        diff = get_geometry_difference_metrics_from_processresult(
            processresult, geom_thematic, reference_union, diff_metric
        )
        diffs[rel_dist] = diff
    return diffs


def get_geometry_difference_metrics_from_processresult(
    processresult, geom_thematic, reference_union, diff_metric
):
    result = processresult.get("result")
    result_diff = processresult.get("result_diff")
    result_diff_min = processresult.get("result_diff_min")
    result_diff_plus = processresult.get("result_diff_plus")
    diff = 0
    original = geom_thematic
    if result_diff is None or result_diff.is_empty or result is None or result.is_empty:
        diff = 0
    elif diff_metric == DiffMetric.SYMMETRICAL_AREA_CHANGE:
        diff = result_diff.area
    elif diff_metric == DiffMetric.SYMMETRICAL_AREA_PERCENTAGE_CHANGE:
        diff = result_diff.area
        if original.area != 0:
            diff = diff * 100 / original.area
    elif diff_metric == DiffMetric.AREA_CHANGE:
        diff = result.area - original.area
    elif diff_metric == DiffMetric.AREA_PERCENTAGE_CHANGE:
        diff = result.area - original.area
        if original.area != 0:
            diff = diff * 100 / original.area
    elif diff_metric == DiffMetric.LENGTH_CHANGE:
        diff = result.length - original.length
    elif diff_metric == DiffMetric.LENGTH_PERCENTAGE_CHANGE:
        diff = result.length - original.length
        if original.length != 0:
            diff = diff * 100 / original.length
    elif diff_metric == DiffMetric.LENGTH_REMOVED:
        if result_diff_min is not None and not result_diff_min.is_empty:
            diff = result_diff_min.length
    elif diff_metric == DiffMetric.LENGTH_ADDED_AND_REMOVED:
        if result_diff_min is not None and not result_diff_min.is_empty:
            diff_min = result_diff_min.length
        else:
            diff_min = 0
        if result_diff_plus is not None and not result_diff_plus.is_empty:
            diff_plus = result_diff_plus.length
        else:
            diff_plus = 0
        diff = diff_plus + diff_min
    elif diff_metric == DiffMetric.REFERENCE_USAGE:
        if not reference_union is None and not reference_union.is_empty:
            reference_union_buffer = _buffered_reference_union(reference_union)
            result_buffer = buffer_pos(result, 0.01)
            reference_usage_geom = safe_intersection(
                result_buffer, reference_union_buffer.local(result_buffer)
            )
        else:
            reference_usage_geom = None
        if reference_usage_geom is not None and not reference_usage_geom.is_empty:
            diff = reference_usage_geom.area
        else:
            diff = 0
    elif diff_metric == DiffMetric.TOTAL_DISTANCE:
        diff = total_vertex_distance(original, result, bidirectional=False)

    # round, so the detected changes are within 10cm, 10cm² or 0.1%
    diff = round(abs(diff), 1)
    return diff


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


def make_feature_collection(features):
    """
    Create a GeoJSON FeatureCollection from a list of GeoJSON features.

    Parameters
    ----------
    features : list[dict]
        List of GeoJSON features (`{"type": "Feature", ...}`).

    Returns
    -------
    dict
        GeoJSON FeatureCollection dictionary.
    """
    return {"type": "FeatureCollection", "features": features}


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


def geojson_geometry_to_shapely(geojson_geometry):
    """
    Convert a GeoJSON geometry object to a Shapely geometry.

    Parameters
    ----------
    geojson_geometry : dict
        GeoJSON geometry object.

    Returns
    -------
    BaseGeometry
        Converted Shapely geometry.
    """
    return shape(geojson_geometry)


def _same_geometry(a, b) -> bool:
    """True when two geometries are equal (identical duplicates are harmless)."""
    try:
        return a.equals(b)
    except Exception:
        return False


def geojson_to_dicts(collection, id_property=None):
    """
    Converts a GeoJSON collection into dictionaries of geometries and properties.

    Parameters:
    collection (dict): The GeoJSON collection to convert.
    id_property (str): The property name to use as the key for the dictionaries. if None, the feature-identifier 'id' is used when available.

    Returns:
    tuple: Two dictionaries:
        - data_dict (dict): A dictionary where keys are the id_property values and values are the geometries.
        - data_dict_properties (dict): A dictionary where keys are the id_property values and values are the properties.
    """
    data_dict = {}
    data_dict_properties = {}
    if collection is None or "features" not in collection:
        return data_dict, data_dict_properties
    for f in collection["features"]:
        if not id_property:
            if "id" in f:
                key = f["id"]
            else:
                raise MissingIdError(
                    "Feature-identifier 'id' not found in GeoJson FeatureCollection. Please provide a Geojson with feature-identifiers or define id_property (name of attribute with unique ids) from the properties"
                )
        else:
            if "properties" in f and id_property in f["properties"]:
                key = f["properties"][id_property]
            else:
                raise MissingIdError(
                    f"Identifier '{id_property}' not found in properties of GeoJson FeatureCollection"
                )
        try:
            geom = shape(f["geometry"])
        except Exception as exc:
            # A missing (null) geometry becomes an empty polygon; anything
            # else that can't be read is reported.
            if f.get("geometry") is not None:
                logging.warning(f"Invalid geometry for feature {key!r}: {exc}")
            geom = Polygon()
        if key in data_dict and not _same_geometry(data_dict[key], geom):
            raise ValueError(
                f"Duplicate feature id {key!r} with different geometries. "
                "Feature ids must be unique. If this is a brdr export with several relevant distances (one row per id and distance), keep one distance first, e.g. gdf[gdf['relevant_distance'] == 2]."
            )
        data_dict[key] = geom
        data_dict_properties[key] = f["properties"]
    return data_dict, data_dict_properties


def _warn_deprecated(old: str, new: str) -> None:
    warnings.warn(
        f"{old} is deprecated and will be removed in a future release; use {new} instead.",
        DeprecationWarning,
        stacklevel=3,
    )


def _require_pyarrow() -> None:
    try:
        import pyarrow  # noqa: F401
    except ImportError as exc:
        raise ImportError(
            "Parquet export requires 'pyarrow'. Install it with: pip install brdr[parquet]"
        ) from exc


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
                logging.error(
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


def build_reverse_index_wkb(d: dict):
    return {g.wkb: k for k, g in d.items()}


def config_fingerprint(config_obj) -> tuple:
    """
    Create a stable, hashable fingerprint for a config-like object.

    This is used for cache keys where config changes should invalidate cached
    process results.
    """

    def _freeze(value):
        if isinstance(value, dict):
            return tuple(sorted((k, _freeze(v)) for k, v in value.items()))
        if isinstance(value, (list, tuple, set)):
            return tuple(_freeze(v) for v in value)
        return value

    return tuple(sorted((key, _freeze(val)) for key, val in vars(config_obj).items()))


def is_brdr_observation(brdr_observation):
    """
    Check whether a value matches the expected BRDR observation structure.

    Parameters
    ----------
    brdr_observation : Any
        Candidate observation object.

    Returns
    -------
    bool
        `True` if structure is valid, else `False`.
    """
    if brdr_observation is None or not isinstance(brdr_observation, dict):
        return False
    if brdr_observation.keys() >= {
        "alignment_date",
        "brdr_version",
        "reference_source",
        "full",
        "area",
        "reference_features",
        "reference_od",
    }:
        return True
    return False


def union_process_result(process_result: ProcessResult) -> ProcessResult:
    """
    Perform a unary union on all geometries within a ProcessResult object.

    This function iterates through all annotated geometric fields in the
    ProcessResult, attempts to merge overlapping or adjacent geometries
    into a single unified structure using a safe unary union operation,
    and updates the result in place.

    Parameters
    ----------
    process_result : ProcessResult
        A dictionary-like or dataclass object containing geometric data
        (typically resulting from a polygon processing operation).
        The keys correspond to specific geometric categories or layers.

    Returns
    -------
    ProcessResult
        The updated ProcessResult object where each valid, non-empty
        geometry has been replaced by its unioned representation.

    Notes
    -----
    - Empty geometries or those that are not instances of `BaseGeometry`
      are ignored.
    - The function utilizes `safe_unary_union` to handle potential
      topological inconsistencies or invalid geometries that might
      cause a standard union to fail.
    - Fields are accessed based on the type annotations of the
      `ProcessResult` class.

    See Also
    --------
    safe_unary_union : The underlying function used for geometric merging.
    ProcessorConfig : Settings that define how these results are generated.
    """
    for key in ProcessResult.__annotations__:
        if key in ["properties", "metadata", "observations"]:
            process_result[key] = process_result.get(key, {})  # noqa
            continue
        value = process_result.get(key, GeometryCollection())  # noqa
        if isinstance(value, BaseGeometry):
            # Real (uncached) validity check: outputs are always valid.
            value = ensure_valid_output(safe_unary_union(value))
        process_result[key] = value  # noqa

    return process_result


def get_relevant_polygons_from_geom(
    geometry: BaseGeometry, buffer_distance: float, mitre_limit
):
    """
    Get only the relevant parts (polygon) from a geometry.
    Points, Lines and Polygons smaller than relevant distance are excluded from the
    result
    """
    if not geometry or geometry.is_empty:
        # If the input geometry is empty or None, do nothing.
        return geometry
    else:
        geometry = safe_unary_union(geometry)
        # Create a GeometryCollection from the input geometry.
        geometry_collection = GeometryCollection(geometry)
        array = []
        for g in geometry_collection.geoms:
            # Ensure each sub-geometry is valid.
            g = make_valid(g)
            if str(g.geom_type) in ["Polygon", "MultiPolygon"]:
                relevant_geom = buffer_neg(
                    g,
                    buffer_distance,
                    mitre_limit=mitre_limit,
                )
                if relevant_geom is not None and not relevant_geom.is_empty:
                    array.append(g)
    return safe_unary_union(array)


def urn_from_geom(geom: BaseGeometry):
    return uuid.UUID(hex=hashlib.sha256(geom.wkb).hexdigest()[::2]).urn
