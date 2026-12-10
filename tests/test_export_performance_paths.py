"""Fast export paths: valid geometries skip the repair, invalid ones are
still repaired, and GeoJSON keeps the full coordinate precision."""

import json

import pyogrio
from shapely import from_wkt
from shapely import has_z

from brdr.geometry_utils import is_valid_cached
from brdr.geometry_utils import normalize_geometry
from brdr.utils.features import _feature_from_geom
from brdr.utils.features import write_featurecollection_to_geopackage

BOWTIE = "POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))"


def test_valid_2d_geometry_is_returned_as_is():
    geom = from_wkt("POLYGON ((0 0, 10 0, 10 10, 0 0))")
    assert is_valid_cached(geom)
    assert normalize_geometry(geom) is geom


def test_invalid_and_3d_geometries_are_still_repaired():
    repaired = normalize_geometry(from_wkt(BOWTIE))
    assert repaired.is_valid and repaired.geom_type == "MultiPolygon"
    flat = normalize_geometry(from_wkt("POLYGON Z ((0 0 1, 10 0 1, 10 10 1, 0 0 1))"))
    assert not has_z(flat) and flat.is_valid


def test_geojson_keeps_full_precision():
    x = 173123.45678901234
    feature = _feature_from_geom(
        from_wkt(f"POLYGON (({x} 1, {x + 1} 1, {x + 1} 2, {x} 1))"), "a"
    )
    coordinates = feature["geometry"]["coordinates"]
    assert coordinates[0][0] == [x, 1.0]
    assert json.loads(json.dumps(feature))["geometry"]["coordinates"][0][0][0] == x


def test_geopackage_export_repairs_only_what_needs_it(tmp_path):
    features = [
        {"type": "Feature", "properties": {"id": i}, "geometry": geometry}
        for i, geometry in enumerate(
            [
                {"type": "Polygon", "coordinates": [[[0, 0], [5, 0], [5, 5], [0, 0]]]},
                json.loads(json.dumps(from_wkt(BOWTIE).__geo_interface__)),
                {
                    "type": "Polygon",
                    "coordinates": [[[0, 0, 1], [5, 0, 1], [5, 5, 1], [0, 0, 1]]],
                },
                None,
            ]
        )
    ]
    path = tmp_path / "out.gpkg"
    write_featurecollection_to_geopackage(
        str(path), {"type": "FeatureCollection", "features": features}, "layer"
    )
    gdf = pyogrio.read_dataframe(path)
    assert len(gdf) == 4
    geoms = list(gdf.geometry)
    assert geoms[0].equals(from_wkt("POLYGON ((0 0, 5 0, 5 5, 0 0))"))
    assert geoms[1].is_valid and geoms[1].area == 50
    assert geoms[2].is_valid and not geoms[2].has_z
    assert geoms[3] is None
