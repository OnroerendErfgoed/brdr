"""Conversions: WKT, GeoJSON, multi-geometries, CRS handling and GML responses."""

import json
import os
import tempfile
from io import BytesIO
from urllib.parse import urlencode

import geopandas as gpd
import pyproj
import requests
from shapely import from_wkt
from shapely import to_wkt
from shapely.geometry import (
    Point,
    LineString,
    Polygon,
    MultiPoint,
    MultiLineString,
    MultiPolygon,
    GeometryCollection,
)


def geodataframe_to_geojson(gdf: gpd.GeoDataFrame) -> dict:
    """Convert a GeoDataFrame to a GeoJSON FeatureCollection ``dict``.

    Unlike ``json.loads(gdf.to_json())`` this also handles date/datetime and
    other non-JSON attribute values, following the rules of
    ``brdr.utils.serialization`` (e.g. ISO 8601 strings, NaN/NaT as ``None``).
    """
    # imported here: brdr.utils imports this module
    from brdr.utils.serialization import dumps_json

    return json.loads(dumps_json(gdf.to_geo_dict(na="null")))


def geom_from_wkt(wkt_string):
    """
    Converts a WellKnownText (WKT) into a shapely-geometry
    Args:
        wkt_string:  WellKnownText (WKT)

    Returns: Shapely geometry

    """
    return from_wkt(wkt_string)


def geom_to_wkt(shapely_geometry):
    """
    Converts a shapely-geometry into WellKnownText (WKT) at full precision
    (no rounding of the coordinates, so the WKT reads back to the same
    geometry).
    Args:
        shapely_geometry:

    Returns: WellKnownText (WKT) - string

    """
    return to_wkt(shapely_geometry, rounding_precision=-1)


def geojson_to_multi(geojson):
    """
    Transforms a geojson: Checks if there are single-geometry-features and transforms them into Multi-geometries, so all objects are of type 'Multi' (or null-geometry).
    It is important that geometry-type is consitent (f.e. in QGIS) to show and style the geojson-layer
    """

    if geojson is None or "features" not in geojson or geojson["features"] is None:
        return geojson
    for f in geojson["features"]:
        if f["geometry"] is None:
            continue
        if f["geometry"]["type"] == "Polygon":
            f["geometry"] = {
                "type": "MultiPolygon",
                "coordinates": [f["geometry"]["coordinates"]],
            }
        elif f["geometry"]["type"] == "LineString":
            f["geometry"] = {
                "type": "MultiLineString",
                "coordinates": [f["geometry"]["coordinates"]],
            }
        elif f["geometry"]["type"] == "Point":
            f["geometry"] = {
                "type": "MultiPoint",
                "coordinates": [f["geometry"]["coordinates"]],
            }
    return geojson


def _iter_collection_members(geometry):
    """Yield the members of a ``GeometryCollection``, flattening nested collections.

    Multi-part members (``MultiPoint``, ``MultiLineString``, ``MultiPolygon``)
    are yielded as-is; only (nested) ``GeometryCollection`` members are
    descended into.
    """
    for geom in geometry.geoms:
        if type(geom) is GeometryCollection:
            yield from _iter_collection_members(geom)
        else:
            yield geom


_TO_MULTI_TYPES = {
    "Point": (Point, MultiPoint),
    "MultiPoint": (Point, MultiPoint),
    "LineString": (LineString, MultiLineString),
    "MultiLineString": (LineString, MultiLineString),
    "Polygon": (Polygon, MultiPolygon),
    "MultiPolygon": (Polygon, MultiPolygon),
}


def to_multi(geometry, geomtype=None):
    """
    Converts a Shapely geometry to its corresponding multi-variant.

    Parameters
    ----------
    geometry : shapely.geometry.base.BaseGeometry or None
        The input geometry to be converted.
    geomtype : str, optional
        The type of geometry to extract and convert: 'Point', 'LineString',
        'Polygon' (or their 'Multi...' names). If None (default), the geometry
        is converted to its own multi-variant.

    Returns
    -------
    shapely.geometry.base.BaseGeometry or None
        The converted multi-geometry; None if `geometry` is None.

    Notes
    -----
    Behaviour for mixed-type input (a ``GeometryCollection``):

    - Nested ``GeometryCollection`` members are flattened recursively, so no
      member is lost because of nesting.
    - With a `geomtype`, only the members of that type are kept (single and
      multi-part members alike, e.g. both ``LineString`` and
      ``MultiLineString`` for 'LineString'); all other members are dropped.
      The result is a (possibly empty) multi-geometry of that type. A
      non-collection geometry of another type also gives an empty
      multi-geometry of the requested type.
    - With `geomtype` None, the result is a flat ``GeometryCollection`` in
      which every point, line and polygon member is replaced by its
      multi-variant; member order is kept.

    Raises
    ------
    TypeError
        If `geomtype` is None and the geometry type is not supported, or if
        `geomtype` is not one of the supported names.

    Examples
    --------
    >>> from shapely.geometry import Point, LineString, Polygon, GeometryCollection
    >>> point = Point(1, 1)
    >>> line = LineString([(0, 0), (1, 1)])
    >>> polygon = Polygon([(0, 0), (1, 1), (1, 0)])
    >>> collection = GeometryCollection([point, line, polygon])
    >>> to_multi(point, 'Point').geom_type
    'MultiPoint'
    >>> to_multi(line, 'LineString').geom_type
    'MultiLineString'
    >>> to_multi(polygon, 'Polygon').geom_type
    'MultiPolygon'
    >>> to_multi(collection, 'Point').geom_type
    'MultiPoint'
    >>> nested = GeometryCollection([point, GeometryCollection([line])])
    >>> len(to_multi(nested, 'LineString').geoms)
    1
    >>> to_multi(collection).geom_type
    'GeometryCollection'
    """
    if geometry is None:
        return geometry
    if geomtype is not None:
        if geomtype not in _TO_MULTI_TYPES:
            raise TypeError("Geometry type not supported: {}".format(geomtype))
        single_cls, multi_cls = _TO_MULTI_TYPES[geomtype]
        if isinstance(geometry, single_cls):
            return multi_cls([geometry])
        if isinstance(geometry, multi_cls):
            return geometry
        if isinstance(geometry, GeometryCollection):
            parts = []
            for geom in _iter_collection_members(geometry):
                if isinstance(geom, single_cls):
                    parts.append(geom)
                elif isinstance(geom, multi_cls):
                    parts.extend(geom.geoms)
            return multi_cls(parts)
        return multi_cls()

    if isinstance(geometry, Point):
        return MultiPoint([geometry]) if not geometry.is_empty else MultiPoint()
    if isinstance(geometry, LineString):
        return (
            MultiLineString([geometry]) if not geometry.is_empty else MultiLineString()
        )
    if isinstance(geometry, Polygon):
        return MultiPolygon([geometry]) if not geometry.is_empty else MultiPolygon()
    if isinstance(geometry, (MultiPoint, MultiLineString, MultiPolygon)):
        return geometry  # Already a multi-variant
    if isinstance(geometry, GeometryCollection):
        multi_geoms = []
        for geom in _iter_collection_members(geometry):
            if isinstance(geom, Point):
                multi_geoms.append(MultiPoint([geom]))
            elif isinstance(geom, LineString):
                multi_geoms.append(MultiLineString([geom]))
            elif isinstance(geom, Polygon):
                multi_geoms.append(MultiPolygon([geom]))
            elif isinstance(geom, (MultiPoint, MultiLineString, MultiPolygon)):
                multi_geoms.append(geom)
        return GeometryCollection(multi_geoms)
    raise TypeError("Geometry type not supported: {}".format(type(geometry)))


def require_crs(crs):
    """
    Check that a CRS was given explicitly and return it unchanged.

    brdr has no default CRS: the user always chooses the CRS of the data
    (e.g. "EPSG:3812" for Belgian Lambert 2008 or "EPSG:31370" for Belgian
    Lambert72). brdr never reprojects.

    Raises
    ------
    ValueError
        If `crs` is None or empty.
    """
    if crs is None or (isinstance(crs, str) and not crs.strip()):
        raise ValueError(
            "A CRS is required: pass the CRS of your data explicitly, e.g. "
            "crs='EPSG:3812' (Belgian Lambert 2008) or crs='EPSG:31370' "
            "(Belgian Lambert72). brdr does not reproject."
        )
    return crs


def to_crs(crs_input):
    """
    Converts a CRS input in any common format to a pyproj CRS

    Parameters:
        crs_input (int | str): A CRS code or name in any format, such as an integer (e.g., 4326),
                               a string like "EPSG:31370", "urn:ogc:def:crs:EPSG::3857", or "WGS 84".

    Returns:
        pyproj CRS object
    """
    try:
        crs = pyproj.CRS.from_user_input(crs_input)
        return crs
    except Exception as e:
        raise ValueError(f"Error interpreting CRS: {e}") from e


def from_crs(crs, format="uri"):
    """
    Converts a pyproj.CRS object to a specific representation.

    Parameters:
        crs (pyproj.CRS): A CRS object from pyproj.
        format (str): The desired output format. Options:
            - "uri": Returns the OGC http URI, e.g.
              "http://www.opengis.net/def/crs/EPSG/0/3812".
            - "id": Returns the EPSG integer code if available.
            - "epsg": Returns the authority string in the format "EPSG:xxxx".

    Returns:
        str | int | None:
            - str for "uri" or "epsg"
            - int for "id"
            - None if the requested representation is not available.

    Raises:
        ValueError: If conversion fails.
    """

    try:
        if format == "uri":
            auth = crs.to_authority()
            # return f"urn:ogc:def:crs:{auth[0]}::{auth[1]}"
            return f"http://www.opengis.net/def/crs/{auth[0]}/0/{auth[1]}"
        elif format == "id":
            return crs.to_epsg()
        elif format == "epsg":
            auth = crs.to_authority()
            return str(auth[0]) + ":" + str(auth[1])
    except Exception as e:
        raise ValueError(f"Error converting CRS: {e}") from e


def gml_response_to_geojson(url, params, timeout=60):
    """
    Fetches a GML (Geography Markup Language) response from a URL,
    reads it using GeoPandas, and converts the result to
    GeoJSON format (as a Python dictionary).

    Args:
        url (str): The URL to fetch the GML data from (e.g., a WFS endpoint).
        params (dict): The parameters to be sent with the GET request
                       (e.g., service, version, request, typeName).

    Returns:
        dict: The geographical data in GeoJSON format.

    Raises:
        requests.exceptions.HTTPError: If the HTTP request fails.
        fiona.errors.DriverError: If the GML data cannot be read correctly.
    """
    # Fetch the GML response
    response = requests.get(url, params, timeout=timeout)
    response.raise_for_status()
    content = response.content

    read_attempts = [
        {"driver": "GML"},
        {"driver": "GML", "engine": "fiona"},
        {},
    ]

    last_exc = None

    # 1) Try reading directly from bytes
    for kwargs in read_attempts:
        try:
            gdf = gpd.read_file(BytesIO(content), **kwargs)
            return geodataframe_to_geojson(gdf)
        except Exception as exc:
            last_exc = exc

    # 2) Fallback: write bytes to temporary .gml file and read explicitly
    tmp_path = None
    try:
        with tempfile.NamedTemporaryFile(delete=False, suffix=".gml") as tmp:
            tmp.write(content)
            tmp_path = tmp.name

        for kwargs in read_attempts:
            try:
                gdf = gpd.read_file(tmp_path, **kwargs)
                return geodataframe_to_geojson(gdf)
            except Exception as exc:
                last_exc = exc
    finally:
        if tmp_path and os.path.exists(tmp_path):
            os.remove(tmp_path)

    # 3) Fallback: let GDAL WFS driver fetch/parse the source directly
    try:
        query = urlencode(params or {}, doseq=True)
        full_url = f"{url}{'&' if '?' in url else '?'}{query}" if query else url

        wfs_read_attempts = [
            {"path": f"WFS:{full_url}", "kwargs": {"driver": "WFS"}},
            {"path": full_url, "kwargs": {"driver": "WFS"}},
            {"path": f"WFS:{full_url}", "kwargs": {"driver": "WFS", "engine": "fiona"}},
            {"path": full_url, "kwargs": {"driver": "WFS", "engine": "fiona"}},
            {"path": full_url, "kwargs": {}},
        ]

        for attempt in wfs_read_attempts:
            try:
                gdf = gpd.read_file(attempt["path"], **attempt["kwargs"])
                return geodataframe_to_geojson(gdf)
            except Exception as exc:
                last_exc = exc
    except Exception as exc:
        last_exc = exc

    # All attempts failed
    raise last_exc
