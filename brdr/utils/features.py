"""Feature collections: building, converting and writing them (GeoJSON, GeoPackage, GeoDataFrame)."""

import json
import logging
import os.path

import geopandas as gpd
import numpy as np
import shapely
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
from shapely import GeometryCollection
from shapely.geometry import shape
from shapely.geometry.base import BaseGeometry
from shapely.geometry.polygon import Polygon

from brdr.logger import get_logger
from brdr.constants import AREA_ATTRIBUTE
from brdr.constants import METADATA_FIELD_NAME
from brdr.constants import OBSERVATION_FIELD_NAME
from brdr.constants import PERIMETER_ATTRIBUTE
from brdr.constants import SHAPE_INDEX_ATTRIBUTE
from brdr.geometry.convert import from_crs
from brdr.geometry.shapes import get_shape_index
from brdr.geometry.normalize import _has_z_or_m
from brdr.geometry.normalize import _warns_zm_dropped
from brdr.geometry.normalize import normalize_geometry
from brdr.logger import LOGGER
from brdr.logger import report
from brdr.typings import ProcessResult
from brdr.utils.common import MissingIdError
from brdr.utils.serialization import dump_json
from brdr.utils.serialization import dumps_json
from brdr.utils.serialization import json_default
from brdr.utils.serialization import to_json_compatible

log = get_logger(__name__)


def _process_result_geometries(process_results, *args, **kwargs):
    """The geometries of process results (``{id: {distance: result}}``)."""
    for results_dict in (process_results or {}).values():
        for process_result in (results_dict or {}).values():
            for value in (process_result or {}).values():
                if isinstance(value, BaseGeometry):
                    yield value


def _featurecollection_geometries(output_path, featurecollection, *args, **kwargs):
    """The (readable) geometries of a GeoJSON-like FeatureCollection."""
    for feature in (featurecollection or {}).get("features") or []:
        geometry = feature.get("geometry")
        if geometry is None:
            continue
        try:
            yield shape(geometry)
        except Exception:
            continue  # reported by the export itself


@_warns_zm_dropped("GeoJSON export", _process_result_geometries)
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
            if process_result is None:
                # e.g. a distance without a (distinct) prediction in evaluate
                continue
            properties = prop_dict.get(relevant_distance, {})
            properties[id_field] = theme_id
            properties.update(process_result.get("properties") or {})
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


# Fields that are kept whole, as one JSON string column, in tabular exports:
# evaluate() and the GRB actualisation read them back from one property.
_JSON_COLUMN_FIELDS = frozenset(
    {
        METADATA_FIELD_NAME,
        OBSERVATION_FIELD_NAME,
        "metadata",
        "observations",
    }
)


def _json_column_value(value):
    return dumps_json(value, ensure_ascii=False)


def _flatten_dict(input_dict: dict, parent_key: str = "", sep: str = "__") -> dict:
    flat = {}
    for key, value in (input_dict or {}).items():
        new_key = f"{parent_key}{sep}{key}" if parent_key else str(key)
        if key in _JSON_COLUMN_FIELDS and isinstance(value, (dict, list)):
            flat[new_key] = _json_column_value(value)
        elif isinstance(value, dict):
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


@_warns_zm_dropped("GeoDataFrame export", _process_result_geometries)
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
                    elif key in _JSON_COLUMN_FIELDS and isinstance(value, dict):
                        row[key] = _json_column_value(value)
                    elif isinstance(value, dict):
                        row.update(_flatten_dict(value, parent_key=key))
                    elif isinstance(value, list):
                        row[key] = dumps_json(value, ensure_ascii=False)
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


def _geojson_coordinates(geom: BaseGeometry) -> list:
    """
    GeoJSON coordinates of a (non-collection) geometry as nested lists, with
    the full float precision. Same structure as the geojson package makes of
    `__geo_interface__`, without its per-coordinate rounding pass in Python.
    """
    if geom.is_empty:
        return []
    geometry_type = geom.geom_type
    include_z = shapely.has_z(geom)
    if geometry_type == "Point":
        return shapely.get_coordinates(geom, include_z=include_z)[0].tolist()
    if geometry_type in ("LineString", "LinearRing", "MultiPoint"):
        return shapely.get_coordinates(geom, include_z=include_z).tolist()
    if geometry_type == "Polygon":
        return [
            shapely.get_coordinates(ring, include_z=include_z).tolist()
            for ring in (geom.exterior, *geom.interiors)
        ]
    # MultiLineString, MultiPolygon
    return [_geojson_coordinates(part) for part in geom.geoms]


def _geojson_geometry_from_shapely(geom: BaseGeometry):
    """Convert Shapely geometry without geojson's default six-decimal rounding."""
    geometry_type = geom.geom_type
    if geometry_type == "LinearRing":
        geometry_type = "LineString"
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
    geometry = geometry_class()
    geometry["coordinates"] = _geojson_coordinates(geom)
    return geometry


@_warns_zm_dropped("GeoPackage export", _featurecollection_geometries)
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
        # Only invalid geometries or those with Z/M values need repair: find
        # them in one vectorized pass instead of normalizing row by row.
        geometries = np.asarray(gdf.geometry.values, dtype=object)
        present = ~shapely.is_missing(geometries)
        to_repair = np.flatnonzero(
            present & (~shapely.is_valid(geometries) | _has_z_or_m(geometries))
        )
        if len(to_repair):
            id_field = next(
                (field for field in ("id", "gid") if field in gdf.columns), None
            )
            geometry_column = gdf.columns.get_loc(gdf.geometry.name)
            for index in to_repair:
                geometry = geometries[index]
                feature_id = (
                    gdf.iat[index, gdf.columns.get_loc(id_field)] if id_field else index
                )
                try:
                    repaired = normalize_geometry(
                        geometry,
                        feature_id=feature_id,
                        context="GeoPackage export",
                    )
                except ValueError as error:
                    LOGGER.error(
                        "Feature %r has an unrepairable geometry during GeoPackage export; exporting an empty geometry (%s).",
                        feature_id,
                        error,
                    )
                    repaired = _empty_geometry_like(geometry)
                gdf.iat[index, geometry_column] = repaired

    # 2. Set CRS
    if gdf.crs is None:
        LOGGER.warning(
            "FeatureCollection has no 'crs' member: GeoPackage is written without CRS."
        )

    # 3. serialize dict and list values to JSON text. Per value: a column that
    # mixes dicts with strings keeps its strings as they are (#492).
    for col in gdf.columns:
        if col == gdf.geometry.name or gdf[col].dtype != object:
            continue
        if gdf[col].map(lambda x: isinstance(x, (dict, list))).any():
            gdf[col] = gdf[col].map(
                lambda x: (
                    json.dumps(x, ensure_ascii=False, default=json_default)
                    if isinstance(x, (dict, list))
                    else x
                )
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
    """``default`` hook for ``json.dump(s)``; alias of
    :func:`brdr.utils.serialization.json_default`.

    Kept for backwards compatibility. Since 0.20.0 it no longer raises
    ``TypeError`` for unknown types but writes them as ``str(obj)`` with a
    warning, like every brdr JSON export.
    """
    return json_default(obj)


@_warns_zm_dropped("GeoJSON file export", _featurecollection_geometries)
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
    warned = set()
    for feature in features:
        props = feature["properties"]
        for key in keys_to_stringify:
            if props[key] is not None:
                props[key] = dumps_json(
                    to_json_compatible(props[key], name=str(key), warned=warned),
                    ensure_ascii=False,
                )

    # create/write file
    parent = os.path.dirname(output_path)
    os.makedirs(parent, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as f:
        dump_json(
            featurecollection,
            f,
            warned=warned,
            indent=2,
            ensure_ascii=False,
        )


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
                report(
                    log,
                    logging.WARNING,
                    "Invalid geometry for feature %r: %s",
                    key,
                    exc,
                )
            geom = Polygon()
        if key in data_dict and not _same_geometry(data_dict[key], geom):
            raise ValueError(
                f"Duplicate feature id {key!r} with different geometries. "
                "Feature ids must be unique. If this is a brdr export with several relevant distances (one row per id and distance), keep one distance first, e.g. gdf[gdf['relevant_distance'] == 2]."
            )
        data_dict[key] = geom
        data_dict_properties[key] = f["properties"]
    return data_dict, data_dict_properties
