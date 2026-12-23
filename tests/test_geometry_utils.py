import unittest
from math import pi
from unittest import mock

import pytest

from shapely import GEOSException, from_wkt, MultiLineString, LineString
from shapely.geometry import MultiPolygon, Point, box, shape
from shapely.geometry import GeometryCollection, LinearRing, Polygon
from shapely import unary_union

from brdr import geometry_utils
from brdr.geometry import operations as geometry_operations
from brdr.geometry_utils import (
    _grid_bounds,
    get_shape_index,
    geom_from_wkt,
    _get_line_substring,
    geojson_to_multi,
    multilinestring_multipoint_from_reference_intersection,
    to_multi,
)
from brdr.graph_utils import longest_linestring_from_multilinestring
from brdr.geometry_utils import buffer_neg
from brdr.geometry_utils import buffer_neg_pos
from brdr.geometry_utils import buffer_pos
from brdr.geometry_utils import geodataframe_to_geojson
from brdr.geometry_utils import get_partitions
from brdr.geometry_utils import safe_difference
from brdr.geometry_utils import safe_intersection
from brdr.geometry_utils import safe_symmetric_difference
from brdr.geometry_utils import safe_union


class TestShapeIndex(unittest.TestCase):
    def test_shape_index_circle(self):
        point = Point(0, 0)
        result = buffer_pos(point, 1.0)
        assert get_shape_index(result.area, result.length) > 0.99
        # exact circle: 4*pi*A/P^2 == 1
        assert get_shape_index(pi, 2 * pi) == pytest.approx(1.0)

    def test_shape_index_0(self):
        assert get_shape_index(0, 0) == -1

    def test_shape_index(self):
        polygon = geom_from_wkt("POLYGON ((0 0, 0 9, 5 10, 10 0, 0 0))")
        shape_index = get_shape_index(polygon.area, polygon.length)
        assert shape_index > 0
        assert shape_index < 1
        # a 1x1 square: 4*pi*1/4^2
        assert get_shape_index(1, 4) == pytest.approx(pi / 4)


class TestBuffering(unittest.TestCase):
    def test_buffer_neg_pos_point(self):
        """Tests buffer_neg_pos with a point geometry."""
        point = Point(0, 0)
        result = buffer_neg_pos(point, 1.0)
        self.assertTrue(result.is_empty)

    def test_buffer_neg_pos_polygon(self):
        """Tests buffer_neg_pos with a polygon geometry."""
        # a 1x1 square is eroded completely by a negative buffer of 0.5
        small = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])
        self.assertTrue(buffer_neg_pos(small, 0.5).is_empty)
        # a larger square is restored (corners are square again after pos buffer
        # with the default join style)
        large = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        result = buffer_neg_pos(large, 0.5)
        self.assertTrue(result.is_valid)
        self.assertLess(large.symmetric_difference(result).area, 1e-9)

    def test_buffer_neg(self):
        """Tests buffer_neg with a point geometry."""
        point = Point(0, 0)
        result = buffer_neg(point, 1.0)
        self.assertTrue(result.is_empty)

    def test_buffer_pos(self):
        """Tests buffer_pos with a point geometry."""
        polygon = Polygon(((-1, -1), (-1, 1), (1, 1), (1, -1)))
        result = buffer_pos(polygon, 1.0)
        # compare the shape, not ring start / orientation / vertex order
        expected = Polygon(((-2, -2), (-2, 2), (2, 2), (2, -2), (-2, -2)))
        self.assertTrue(result.equals(expected))


class TestSafeOperations(unittest.TestCase):
    def test_safe_union(self):
        """Tests safe_union with two points."""
        polygon_a = Polygon(((0, 0), (1, 0), (1, 1), (0, 1), (0, 0)))
        polygon_b = Polygon(((1, 0), (2, 0), (2, 1), (1, 1), (1, 0)))
        result = safe_union(polygon_a, polygon_b)
        print(result)
        self.assertEqual(result.area, 2)

    @staticmethod
    def _run_with_geos_exception(name, geom_a, geom_b):
        """Run safe_<name> while the shapely operation fails on its first call."""
        real = getattr(geometry_operations, name)
        calls = []

        def flaky(*args, **kwargs):
            calls.append(args)
            if len(calls) == 1:
                raise GEOSException("TopologyException: found non-noded intersection")
            return real(*args, **kwargs)

        with mock.patch.object(geometry_operations, name, side_effect=flaky):
            result = getattr(geometry_utils, f"safe_{name}")(geom_a, geom_b)
        assert len(calls) == 2, "the GEOSException fallback was not reached"
        return result

    def test_safe_union_geos_exception(self):
        """The GEOSException fallback (buffer both inputs by 1e-7) is used.

        Regression: GRB "non-noded intersection" case (5279302). The shapely
        operation is patched to fail once, so this does not depend on the
        installed GEOS version.
        """
        polygon_a = box(0, 0, 1, 1)
        polygon_b = box(1, 0, 2, 1)
        result = self._run_with_geos_exception("union", polygon_a, polygon_b)
        self.assertTrue(result.is_valid)
        self.assertFalse(result.is_empty)
        self.assertAlmostEqual(result.area, 2, delta=1e-5)

    def test_safe_intersection(self):
        """Tests safe_intersection with two disjoint polygons."""
        polygon_a = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])
        polygon_b = Polygon([(2, 2), (3, 2), (3, 3), (2, 3)])
        result = safe_intersection(polygon_a, polygon_b)
        self.assertTrue(result.is_empty)

    def test_safe_intersection_geos_exception(self):
        """The GEOSException fallback (buffer both inputs by 1e-7) is used.

        Regression: GRB "non-noded intersection" case (5279302). The shapely
        operation is patched to fail once, so this does not depend on the
        installed GEOS version.
        """
        polygon_a = box(0, 0, 2, 2)
        polygon_b = box(1, 1, 3, 3)
        result = self._run_with_geos_exception("intersection", polygon_a, polygon_b)
        self.assertTrue(result.is_valid)
        self.assertFalse(result.is_empty)
        self.assertAlmostEqual(result.area, 1, delta=1e-5)

    def test_safe_difference(self):
        """Tests safe_difference with a polygon contained within another."""
        polygon_a = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])
        polygon_b = Polygon([(0.2, 0.2), (0.8, 0.2), (0.8, 0.8), (0.2, 0.8)])
        result = safe_difference(polygon_a, polygon_b)
        self.assertTrue(result.is_valid)
        self.assertAlmostEqual(result.area, 0.64)
        self.assertEqual(len(result.interiors), 1)

    def test_safe_difference_geos_exception(self):
        """The GEOSException fallback (buffer both inputs by 1e-7) is used.

        Regression: GRB "non-noded intersection" case (5279302). The shapely
        operation is patched to fail once, so this does not depend on the
        installed GEOS version.
        """
        polygon_a = box(0, 0, 2, 2)
        polygon_b = box(1, 1, 3, 3)
        result = self._run_with_geos_exception("difference", polygon_a, polygon_b)
        self.assertTrue(result.is_valid)
        self.assertFalse(result.is_empty)
        self.assertAlmostEqual(result.area, 3, delta=1e-5)

    def test_geojson_to_multi(self):
        geojson = {
            "type": "FeatureCollection",
            "name": "test",
            "crs": {
                "type": "name",
                "properties": {"name": "urn:ogc:def:crs:EPSG::31370"},
            },
            "features": [
                {
                    "type": "Feature",
                    "properties": {"fid": 1, "id": 1, "theme_identifier": "1"},
                    "geometry": {
                        "type": "Polygon",
                        "coordinates": [
                            [
                                [170020.885142877610633, 171986.324472956912359],
                                [170078.339491307124263, 172031.344329243671382],
                                [170049.567976467020344, 172070.009247593494365],
                                [169971.609697333740769, 172057.093288242496783],
                                [170020.885142877610633, 171986.324472956912359],
                            ]
                        ],
                    },
                }
            ],
        }

        geojson_multi = geojson_to_multi(geojson)
        for feature in geojson_multi["features"]:
            geom = shape(feature["geometry"])
            assert geom.geom_type == "MultiPolygon"

    def test_safe_symmetric_difference(self):
        """Tests safe_symmetric_difference with two disjoint polygons."""
        polygon_a = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])
        polygon_b = Polygon([(2, 2), (3, 2), (3, 3), (2, 3)])
        result = safe_symmetric_difference(polygon_a, polygon_b)
        self.assertTrue(result.is_valid)
        self.assertAlmostEqual(result.area, 2)

    def test_safe_symmetric_difference_geos_exception(self):
        """The GEOSException fallback (buffer both inputs by 1e-7) is used.

        Regression: GRB "non-noded intersection" case (5279302). The shapely
        operation is patched to fail once, so this does not depend on the
        installed GEOS version.
        """
        polygon_a = box(0, 0, 2, 2)
        polygon_b = box(1, 1, 3, 3)
        result = self._run_with_geos_exception(
            "symmetric_difference", polygon_a, polygon_b
        )
        self.assertTrue(result.is_valid)
        self.assertFalse(result.is_empty)
        self.assertAlmostEqual(result.area, 6, delta=1e-5)

    def test_get_partitions(self):
        # Test partition function
        delta = 2.0
        sample_geom = Polygon([(0, 0), (0, 10), (10, 10), (10, 0)])
        filtered_partitions = get_partitions(sample_geom, delta)

        # No cell count: partitioning may change (#259). Check the contract.
        assert isinstance(filtered_partitions, list)
        assert filtered_partitions
        for partition in filtered_partitions:
            assert isinstance(partition, Polygon)
            assert partition.intersects(sample_geom)
        union = unary_union(filtered_partitions)
        assert union.covers(sample_geom)
        # cells do not overlap: the summed area equals the area of the union
        assert sum(p.area for p in filtered_partitions) == pytest.approx(union.area)

    def test_get_line_substring(self):
        reference_border = from_wkt(
            "LINESTRING (173033.61378717 171235.23224897, 173044.62370718 171235.00223297)"
        )
        p_start_snapped = from_wkt("POINT (173044.34383518 171238.32223297)")
        p_end_snapped = from_wkt("POINT (173037.69801117 171242.68933697)")
        distance_start_end = 1.896910811714787

        line_substring = _get_line_substring(
            reference_border, p_start_snapped, p_end_snapped, distance_start_end
        )
        # Regression edb529e (found in brdrQ): this used to return a
        # MultiLineString; a single LineString is required.
        assert line_substring.geom_type == "LineString"


class TestGridBounds(unittest.TestCase):
    def test_grid_bounds_empty_polygon(self):
        """Tests grid_bounds with an empty polygon."""
        polygon = Polygon()
        result = _grid_bounds(polygon, 1.0)
        self.assertEqual(result, polygon)

    def test_grid_bounds_small_grid(self):
        """Tests grid_bounds with a small area not requiring grid division."""
        polygon = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])
        result = _grid_bounds(polygon, 2.0)
        self.assertEqual(len(result), 1)

    def test_grid_bounds_grid_division(self):
        """Tests grid_bounds with an area requiring grid"""
        polygon = Polygon([(0, 0), (0, 5), (5, 5), (5, 0), (0, 0)])
        result = _grid_bounds(polygon, 1.0)
        # regular delta x delta grid; update if #259 changes the partitioning
        self.assertEqual(len(result), 25)


class TestLongestLinestring(unittest.TestCase):
    def test_longest_linestring_from_multilinestring(self):
        """Tests longest_linestring_from_multilinestring"""
        # Example MultiLineString with overshoots
        mls = MultiLineString(
            [
                LineString([(0, 0), (1, 1)]),
                LineString([(1, 1), (2, 2)]),
                LineString([(2, 2), (3, 3)]),
                LineString([(3, 3), (4, 4)]),
                LineString([(1, 1), (1, 2)]),  # overshoot
                LineString([(2, 2), (2, 3)]),  # overshoot
            ]
        )
        result = longest_linestring_from_multilinestring(mls)
        # the longest path is the unique chain 0,0 -> 4,4 (the overshoots are shorter)
        assert result.equals(LineString([(0, 0), (4, 4)]))


class TestGeodataframeToGeojson(unittest.TestCase):
    def test_datetime_and_numpy_values_are_serialized(self):
        import geopandas as gpd
        import numpy as np
        import pandas as pd

        gdf = gpd.GeoDataFrame(
            {
                "LastUpdDTS": [pd.Timestamp("2018-10-06 15:27:28")],
                "count": [np.int64(3)],
            },
            geometry=[Point(0, 0)],
            crs="EPSG:31370",
        )
        result = geodataframe_to_geojson(gdf)
        props = result["features"][0]["properties"]
        assert result["type"] == "FeatureCollection"
        assert props["LastUpdDTS"] == "2018-10-06T15:27:28"
        assert props["count"] == 3


def test_geom_to_wkt_keeps_full_precision():
    import numpy as np
    import shapely

    from brdr.geometry_utils import geom_to_wkt

    polygon = shapely.Polygon(
        [
            (173456.123456789012, 201234.987654321098),
            (173466.1, 201234.9),
            (173460.0000000001, 201244.3),
        ]
    )
    back = shapely.from_wkt(geom_to_wkt(polygon))
    assert np.array_equal(
        shapely.get_coordinates(back), shapely.get_coordinates(polygon)
    )


class TestMultilinestringMultipointFromReferenceIntersection:
    """Regression tests for #384 (the TypeError was built but never raised)."""

    def test_graph_utils_reexports_the_same_function(self):
        from brdr import graph_utils

        assert (
            graph_utils.multilinestring_multipoint_from_reference_intersection
            is multilinestring_multipoint_from_reference_intersection
        )

    def test_flat_collection(self):
        geom = from_wkt(
            "GEOMETRYCOLLECTION (POINT (5 5), LINESTRING (0 0, 1 1), "
            "POLYGON ((10 10, 11 10, 11 11, 10 11, 10 10)))"
        )
        lines, points = multilinestring_multipoint_from_reference_intersection(geom)
        assert points.equals(from_wkt("MULTIPOINT ((5 5))"))
        assert lines.geom_type == "MultiLineString"
        assert lines.length == pytest.approx(2**0.5 + 4)

    def test_nested_and_empty_collections_are_flattened(self):
        geom = from_wkt(
            "GEOMETRYCOLLECTION (POINT (5 5), GEOMETRYCOLLECTION EMPTY, "
            "GEOMETRYCOLLECTION (LINESTRING (0 0, 1 1), "
            "GEOMETRYCOLLECTION (POINT (7 7))))"
        )
        lines, points = multilinestring_multipoint_from_reference_intersection(geom)
        assert points.equals(from_wkt("MULTIPOINT ((5 5), (7 7))"))
        assert lines.equals(from_wkt("MULTILINESTRING ((0 0, 1 1))"))

    def test_linearring_member_is_a_line(self):
        ring = LinearRing([(0, 0), (1, 0), (1, 1)])
        geom = GeometryCollection([ring])
        lines, points = multilinestring_multipoint_from_reference_intersection(geom)
        assert points.is_empty
        assert lines.length == pytest.approx(ring.length)

    def test_unexpected_member_type_raises(self):
        unexpected = mock.MagicMock()
        unexpected.geom_type = "Unexpected"
        collection = mock.MagicMock(spec=GeometryCollection)
        collection.geoms = [Point(0, 0), unexpected]
        with pytest.raises(TypeError, match="Unexpected"):
            multilinestring_multipoint_from_reference_intersection(collection)

    def test_unexpected_type_raises(self):
        with pytest.raises(TypeError, match="could not be interpreted"):
            multilinestring_multipoint_from_reference_intersection(object())


NESTED_GC = from_wkt(
    "GEOMETRYCOLLECTION ("
    "POINT (0 0), "
    "GEOMETRYCOLLECTION ("
    "LINESTRING (0 0, 1 1), "
    "MULTILINESTRING ((2 2, 3 3), (4 4, 5 5)), "
    "POINT (9 9), "
    "GEOMETRYCOLLECTION (POLYGON ((0 0, 1 0, 1 1, 0 0)))"
    "), "
    "MULTIPOLYGON (((10 10, 11 10, 11 11, 10 10))), "
    "LINESTRING (6 6, 7 7)"
    ")"
)


class TestToMulti:
    """Regression tests for #392 (nested GeometryCollections lost members)."""

    @pytest.mark.parametrize("geomtype", ["LineString", "MultiLineString"])
    def test_nested_collection_keeps_all_lines(self, geomtype):
        result = to_multi(NESTED_GC, geomtype)
        assert result.geom_type == "MultiLineString"
        assert result.equals(
            from_wkt("MULTILINESTRING ((0 0, 1 1), (2 2, 3 3), (4 4, 5 5), (6 6, 7 7))")
        )

    def test_nested_collection_keeps_all_points(self):
        result = to_multi(NESTED_GC, "Point")
        assert result.geom_type == "MultiPoint"
        assert result.equals(from_wkt("MULTIPOINT ((0 0), (9 9))"))

    def test_nested_collection_keeps_all_polygons(self):
        result = to_multi(NESTED_GC, "Polygon")
        assert result.geom_type == "MultiPolygon"
        assert len(result.geoms) == 2
        assert result.equals(
            from_wkt(
                "MULTIPOLYGON (((0 0, 1 0, 1 1, 0 0)), ((10 10, 11 10, 11 11, 10 10)))"
            )
        )

    def test_nested_collection_without_geomtype_is_flattened(self):
        result = to_multi(NESTED_GC)
        assert result.geom_type == "GeometryCollection"
        assert [g.geom_type for g in result.geoms] == [
            "MultiPoint",
            "MultiLineString",
            "MultiLineString",
            "MultiPoint",
            "MultiPolygon",
            "MultiPolygon",
            "MultiLineString",
        ]

    def test_flat_collection_unchanged(self):
        gc = from_wkt(
            "GEOMETRYCOLLECTION (POINT (0 0), LINESTRING (0 0, 1 1), "
            "POLYGON ((0 0, 1 0, 1 1, 0 0)))"
        )
        assert to_multi(gc, "LineString").equals(
            from_wkt("MULTILINESTRING ((0 0, 1 1))")
        )
        assert to_multi(gc, "Point").equals(from_wkt("MULTIPOINT ((0 0))"))
        assert len(to_multi(gc, "Polygon").geoms) == 1

    def test_other_type_gives_empty_multi(self):
        result = to_multi(from_wkt("POINT (0 0)"), "LineString")
        assert result.geom_type == "MultiLineString"
        assert result.is_empty

    def test_single_and_none(self):
        assert to_multi(None) is None
        assert to_multi(from_wkt("POLYGON EMPTY")).geom_type == "MultiPolygon"
        line = from_wkt("LINESTRING (0 0, 1 1)")
        assert to_multi(line).geom_type == "MultiLineString"

    def test_unknown_geomtype_raises(self):
        with pytest.raises(TypeError, match="not supported"):
            to_multi(from_wkt("POINT (0 0)"), "Curve")


class TestFillAndRemoveGaps:
    """Regression #466: narrow extra parts were kept or removed by part order."""

    MAIN = box(0, 0, 20, 20)
    ISLAND = box(25, 5, 26.5, 6.5)  # 1.5 m wide, narrower than rd = 2

    @staticmethod
    def _multi(*parts):
        return MultiPolygon(list(parts))

    @pytest.mark.parametrize("island_first", [False, True])
    def test_narrow_island_removed_in_both_orders(self, island_first):
        parts = [self.ISLAND, self.MAIN] if island_first else [self.MAIN, self.ISLAND]
        result = geometry_utils.fill_and_remove_gaps(self._multi(*parts), 2.0)
        assert result.symmetric_difference(self.MAIN).area == pytest.approx(0, abs=1e-6)

    def test_wide_part_is_kept_in_both_orders(self):
        wide = box(30, 0, 40, 10)
        for parts in ([self.MAIN, wide], [wide, self.MAIN]):
            result = geometry_utils.fill_and_remove_gaps(self._multi(*parts), 2.0)
            assert result.area == pytest.approx(self.MAIN.area + wide.area)

    def test_narrow_only_geometry_is_not_emptied(self):
        result = geometry_utils.fill_and_remove_gaps(self.ISLAND, 2.0)
        assert result.area == pytest.approx(self.ISLAND.area)
        two = self._multi(self.ISLAND, box(30, 5, 31, 6))
        assert geometry_utils.fill_and_remove_gaps(two, 2.0).area == pytest.approx(
            two.area
        )

    def test_narrow_hole_is_filled(self):
        holed = Polygon(self.MAIN.exterior.coords, [box(5, 5, 6, 6).exterior.coords])
        result = geometry_utils.fill_and_remove_gaps(holed, 2.0)
        assert result.area == pytest.approx(self.MAIN.area)


def test_fill_and_remove_gaps_removed_narrow_part_leaves_no_hole_islands():
    """Regression #483 (S4): the holes of a removed narrow part were added back
    as stray polygons."""
    geom = from_wkt(
        "MULTIPOLYGON(((0 0,100 0,100 100,0 100,0 0)),"
        "((200 0,203 0,203 3,200 3,200 0),(201 1,202 1,202 2,201 2,201 1)))"
    )
    result = geometry_utils.fill_and_remove_gaps(geom, 5)
    assert result.symmetric_difference(box(0, 0, 100, 100)).area == pytest.approx(
        0, abs=1e-6
    )
