import unittest
from urllib.parse import parse_qs, urlparse

import pytest
from shapely.geometry import Polygon, Point
from shapely.ops import unary_union

from brdr.utils import (
    get_geodataframe_from_process_results,
    get_collection,
    get_geometry_difference_metrics_from_processresults,
)
from brdr.utils import polygonize_reference_data


class TestUtils(unittest.TestCase):
    def test_polygonize_reference_data_no_overlap(self):
        """Tests polygonize_reference_data with non-overlapping polygons."""
        data = {
            "ref1": Polygon([(0, 0), (1, 0), (1, 1), (0, 1)]),
            "ref2": Polygon([(2, 2), (3, 2), (3, 3), (2, 3)]),
        }
        result = polygonize_reference_data(data.copy())
        # Assert expected number of features and new keys
        self.assertEqual(len(result), 2)
        self.assertIn("1", result.keys())
        self.assertIn("2", result.keys())

    def test_polygonize_reference_data_simple_overlap(self):
        """Tests polygonize_reference_data with a simple overlapping case."""
        data = {
            "ref1": Polygon([(0, 0), (2, 0), (2, 1), (1, 1), (0, 0.5)]),
            "ref2": Polygon([(1, 0), (3, 0), (3, 2), (1, 2)]),
        }
        result = polygonize_reference_data(data.copy())
        # The two polygons overlap in a unit square: 3 faces (ref1 only, the
        # overlap, ref2 only) of area 0.75, 1 and 3 (by construction).
        assert sorted(geom.area for geom in result.values()) == pytest.approx(
            [0.75, 1, 3]
        )
        # no overlaps between faces, and nothing lost or gained
        union = data["ref1"].union(data["ref2"])
        assert sum(geom.area for geom in result.values()) == pytest.approx(union.area)
        assert unary_union(list(result.values())).symmetric_difference(
            union
        ).area == pytest.approx(0)
        # new, numeric keys are used
        assert all(key.isdigit() for key in result)

    def test_diffs_from_process_results_complete(self):
        """Tests diffs_from_process_results with complete data."""
        # Mock data
        geom_thematic = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        dict_processresult = {
            10: {
                "result": Polygon([(0, 0), (8, 0), (8, 8), (0, 8)]),
                "result_diff": Polygon([(2, 2), (6, 2), (6, 6), (2, 6)]),
            }
        }
        expected_diffs = {10: 16.0}

        assert expected_diffs == get_geometry_difference_metrics_from_processresults(
            dict_processresult, geom_thematic, reference_union=None
        )

    def test_get_geojsons_from_process_results_skips_missing_results(self):
        # evaluate() leaves None for distances without a (distinct) prediction
        from brdr.utils.features import get_geojsons_from_process_results

        process_results = {
            "theme_1": {
                1.0: {"result": Point(0, 0), "properties": {"score": 10}},
                2.0: None,
            }
        }
        from pyproj import CRS

        collections = get_geojsons_from_process_results(
            process_results, crs=CRS.from_epsg(31370), id_field="theme_id"
        )
        self.assertEqual(len(collections["result"]["features"]), 1)

    def test_get_geodataframe_from_process_results_flattened(self):
        process_results = {
            "theme_1": {
                1.0: {
                    "result": Point(0, 0),
                    "result_diff": Point(1, 1),
                    "properties": {"score": 10, "nested": {"flag": True}},
                }
            }
        }

        gdf = get_geodataframe_from_process_results(
            process_results=process_results,
            crs="EPSG:31370",
            id_field="theme_id",
        )

        self.assertEqual(len(gdf), 1)
        self.assertEqual(gdf.geometry.name, "result")
        self.assertIn("theme_id", gdf.columns)
        self.assertIn("relevant_distance", gdf.columns)
        self.assertIn("result_diff", gdf.columns)
        self.assertIn("properties__score", gdf.columns)
        self.assertIn("properties__nested__flag", gdf.columns)
        self.assertEqual(gdf.iloc[0]["theme_id"], "theme_1")
        self.assertEqual(gdf.iloc[0]["relevant_distance"], 1.0)
        self.assertEqual(gdf.iloc[0]["properties__score"], 10)
        self.assertTrue(gdf.iloc[0]["properties__nested__flag"])


def test_get_collection(callback_grb_response, requests_mock):
    limit = 100
    crs = "EPSG:31370"
    bbox = "173500,173500,174000,174000"
    ref_url = (
        "https://geo.api.vlaanderen.be/Adpf/ogc/features/collections/Adpf2023/items?"
    )
    params = {"limit": limit, "crs": crs, "bbox-crs": crs, "bbox": bbox}
    collection = get_collection(url=ref_url, params=params)

    # the mock answers with its own features whatever is asked: all must come back
    assert len(collection["features"]) == len(callback_grb_response["features"])
    # the parameters must reach the service (the mock ignores them)
    request = requests_mock.calls[-1].request
    assert request.url.startswith(ref_url)
    query = parse_qs(urlparse(request.url).query)
    assert query["limit"] == [str(limit)]
    assert query["bbox"] == [bbox]
    assert query["crs"] == [crs]


def test_bbox_filter_uses_wfs_syntax_for_wfs_requests():
    from shapely.geometry import box

    from brdr.geometry_utils import to_crs
    from brdr.utils.http import _with_bbox_filter

    params = {"SERVICE": "WFS", "REQUEST": "GetFeature"}
    result = _with_bbox_filter(params, box(1, 2, 3, 4), to_crs("EPSG:31370"))

    assert result["BBOX"] == (
        "1.0,2.0,3.0,4.0,http://www.opengis.net/def/crs/EPSG/0/31370"
    )
    assert "bbox-crs" not in result
    assert "BBOX" not in params  # input is not mutated


def test_bbox_filter_uses_ogc_api_syntax_otherwise():
    from shapely.geometry import box

    from brdr.geometry_utils import to_crs
    from brdr.utils.http import _with_bbox_filter

    result = _with_bbox_filter({"limit": 10}, box(1, 2, 3, 4), to_crs("EPSG:31370"))

    assert result["bbox"] == "1.0,2.0,3.0,4.0"
    assert result["bbox-crs"] == "http://www.opengis.net/def/crs/EPSG/0/31370"


def test_utils_package_keeps_the_public_api():
    """brdr.utils was one module: everything public stays importable from it."""
    import inspect

    import brdr.utils
    from brdr.utils import common, features, http, metrics

    expected = {"DEFAULT_REQUEST_TIMEOUT", "DEFAULT_LINE_STABILITY_TOLERANCE"}
    for module in (common, features, http, metrics):
        expected |= {
            name
            for name, value in vars(module).items()
            if not name.startswith("_")
            and (inspect.isfunction(value) or inspect.isclass(value))
            and value.__module__ == module.__name__
        }
    assert expected <= set(dir(brdr.utils))
    assert set(brdr.utils.__all__) == expected
