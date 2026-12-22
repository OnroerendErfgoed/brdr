import unittest
from unittest.mock import patch

import numpy as np
import pytest
from shapely import from_wkt, hausdorff_distance
from shapely.geometry import GeometryCollection, Polygon

from brdr.aligner import Aligner
from brdr.be.grb.enums import GRBType
from brdr.be.grb.loader import GRBActualLoader
from brdr.constants import PREDICTION_COUNT
from brdr.constants import PREDICTION_SCORE
from brdr.constants import STABILITY
from brdr.constants import ZERO_STREAK
from brdr.enums import AlignerResultType
from brdr.loader import DictLoader
from brdr.predictor import AlignerPredictor


def _predictions(prediction_result, theme_id="theme_id"):
    """Return {rd: result_geometry} of the entries flagged as a prediction."""
    return {
        rd: res["result"]
        for rd, res in prediction_result.results[theme_id].items()
        if PREDICTION_SCORE in res["properties"]
    }


class TestAligner(unittest.TestCase):
    def setUp(self):
        # Create a sample geometry for testing
        self.sample_aligner = Aligner(crs="EPSG:31370")
        self.sample_geom = Polygon([(0, 0), (0, 10), (10, 10), (10, 0)])

    def test_predictor(self):
        # Load thematic data & reference data
        thematic_dict = {"theme_id": from_wkt("POLYGON ((0 0, 0 9, 5 10, 10 0, 0 0))")}
        # ADD A REFERENCE POLYGON TO REFERENCE DICTIONARY
        reference_dict = {"ref_id": from_wkt("POLYGON ((0 1, 0 10,8 10,10 1,0 1))")}
        # LOAD THEMATIC DICTIONARY
        self.sample_aligner.load_thematic_data(DictLoader(thematic_dict))
        # LOAD REFERENCE DICTIONARY
        self.sample_aligner.load_reference_data(DictLoader(reference_dict))
        series = np.arange(0, 310, 10, dtype=int) / 100
        # predict which relevant distances are interesting to propose as resulting
        # geometry

        prediction_result = self.sample_aligner.predict(series)
        self.assertEqual(len(prediction_result.results), len(thematic_dict))
        # Every requested distance is returned, and at least one of them is a
        # stable prediction (without any prediction the predictor is useless).
        self.assertEqual(set(prediction_result.results["theme_id"]), set(series))
        predictions = _predictions(prediction_result)
        self.assertGreaterEqual(len(predictions), 1)
        thematic = thematic_dict["theme_id"]
        reference = reference_dict["ref_id"]
        for rd, geom in predictions.items():
            self.assertTrue(geom.is_valid and not geom.is_empty)
            # An alignment moves the boundary by about rd (corners may exceed it a bit)
            self.assertLessEqual(hausdorff_distance(geom, thematic), 1.5 * rd)
        # The prediction at the largest distance has moved towards the reference
        best = predictions[max(predictions)]
        self.assertLess(
            best.symmetric_difference(reference).area,
            thematic.symmetric_difference(reference).area,
        )

    def test_predictor_single_value(self):
        # Load thematic data & reference data
        thematic_dict = {"theme_id": from_wkt("POLYGON ((0 0, 0 9, 5 10, 10 0, 0 0))")}
        # ADD A REFERENCE POLYGON TO REFERENCE DICTIONARY
        reference_dict = {"ref_id": from_wkt("POLYGON ((0 1, 0 10,8 10,10 1,0 1))")}
        # LOAD THEMATIC DICTIONARY
        self.sample_aligner.load_thematic_data(DictLoader(thematic_dict))
        # LOAD REFERENCE DICTIONARY
        self.sample_aligner.load_reference_data(DictLoader(reference_dict))
        series = [3]
        # predict which relevant distances are interesting to propose as resulting
        # geometry

        prediction_result = self.sample_aligner.predict(series)
        self.assertEqual(len(prediction_result.results), len(thematic_dict))
        # Only the requested distance is processed and returned
        self.assertEqual(list(prediction_result.results["theme_id"]), series)
        result = prediction_result.results["theme_id"][3]["result"]
        thematic = thematic_dict["theme_id"]
        reference = reference_dict["ref_id"]
        self.assertTrue(result.is_valid and not result.is_empty)
        self.assertLessEqual(hausdorff_distance(result, thematic), 3 + 1e-6)
        # rd=3 is large enough to snap onto the reference
        self.assertLess(
            result.symmetric_difference(reference).area,
            thematic.symmetric_difference(reference).area,
        )

    @pytest.mark.xfail(
        strict=True,
        reason="#70 de-duplication of predictions is not active anymore: the "
        "predictions at rd 2.9 and 5.7 give the same geometry (symmetric "
        "difference ~4e-8 m2). Found while strengthening the test (#428).",
    )
    @pytest.mark.usefixtures("callback_grb_response")
    def test_predictor_double_prediction(self):
        """
        Regression #70: a double prediction is filtered out of the predictions.
        This testdata has predictions at 0.0, 2.9, 5.4 and 5.7; the ones at 2.9
        and 5.7 are the same geometry, so only one of them may be returned.
        """
        # Initiate an Aligner
        aligner = Aligner(crs="EPSG:31370")
        # Load thematic data & reference data
        loader = DictLoader(
            {
                "id1": from_wkt(
                    "MultiPolygon Z (((138430.4033999964594841 194082.86080000177025795 0, 138422.19659999758005142 194080.36510000005364418 0, 138419.01550000160932541 194079.34930000081658363 0, 138412.59849999845027924 194077.14139999821782112 0, 138403.65579999983310699 194074.06430000066757202 0, 138402.19910000264644623 194077.67480000108480453 0, 138401.83420000225305557 194078.57939999923110008 0, 138400.89329999685287476 194080.91140000149607658 0, 138400.31650000065565109 194080.67880000174045563 0, 138399.27300000190734863 194083.37680000066757202 0, 138405.93310000002384186 194085.95410000160336494 0, 138413.51049999892711639 194088.80620000138878822 0, 138427.25680000334978104 194094.29969999939203262 0, 138430.4033999964594841 194082.86080000177025795 0)))"
                )
            }
        )
        aligner.load_thematic_data(loader)
        loader = GRBActualLoader(grb_type=GRBType.ADP, partition=1000, aligner=aligner)
        aligner.load_reference_data(loader)

        series = np.arange(0, 810, 10, dtype=int) / 100
        # predict which relevant distances are interesting to propose as resulting geometry
        aligner_result = aligner.predict(relevant_distances=series)

        process_results_predicted = aligner_result.get_results(
            aligner=aligner, result_type=AlignerResultType.PREDICTIONS
        )
        geoms = [res["result"] for res in process_results_predicted["id1"].values()]
        assert len(geoms) >= 1
        for i, geom_a in enumerate(geoms):
            for geom_b in geoms[i + 1 :]:
                # no two predictions may be the same geometry (tolerance 1e-6 m2)
                assert geom_a.symmetric_difference(geom_b).area > 1e-6

    def test_predictor_point(self):
        # Load thematic data & reference data
        thematic_dict = {"theme_id": from_wkt("POINT (0 0)")}
        # ADD A REFERENCE POLYGON TO REFERENCE DICTIONARY
        reference_dict = {"ref_id": from_wkt("POLYGON ((0 1, 0 10,8 10,10 1,0 1))")}
        # LOAD THEMATIC DICTIONARY
        self.sample_aligner.load_thematic_data(DictLoader(thematic_dict))
        # LOAD REFERENCE DICTIONARY
        self.sample_aligner.load_reference_data(DictLoader(reference_dict))
        series = np.arange(0, 310, 10, dtype=int) / 100
        # predict which relevant distances are interesting to propose as resulting
        # geometry

        prediction_result = self.sample_aligner.predict(
            series,
        )
        self.assertEqual(len(prediction_result.results), len(thematic_dict))
        assert (
            prediction_result.results["theme_id"][0.0]["properties"][PREDICTION_COUNT]
            >= 1
        )

    @pytest.mark.usefixtures("callback_grb_response")
    def test_predictor_line(self):
        # Load thematic data & reference data
        thematic_dict = {
            "theme_id": from_wkt(
                "LINESTRING (171741.11190000033820979 171839.01070547936251387, 171751.68948904142598622 171847.23771917796693742, 171762.26707808251376264 171855.69979041084297933, 171772.72713835645117797 171862.9865739724773448, 171783.53978493178146891 171870.8610013697471004, 171794.94007534274714999 171877.79519862998859026, 171801.87427260301774368 171884.2592808217741549)"
            )
        }
        self.sample_aligner.load_thematic_data(DictLoader(thematic_dict))
        # LOAD REFERENCE DICTIONARY
        self.sample_aligner.load_reference_data(
            GRBActualLoader(
                aligner=self.sample_aligner, grb_type=GRBType.ADP, partition=1000
            )
        )
        series = np.arange(0, 310, 10, dtype=int) / 100
        # predict which relevant distances are interesting to propose as resulting
        # geometry
        prediction_result = self.sample_aligner.predict(
            relevant_distances=series,
        )
        self.assertEqual(len(prediction_result.results), len(thematic_dict))
        assert (
            prediction_result.results["theme_id"][0.0]["properties"][PREDICTION_COUNT]
            >= 1
        )

    def test_predictor_poly_to_point(self):
        # Load thematic data & reference data
        thematic_dict = {
            "theme_id": from_wkt(
                "MULTIPOLYGON (((171807.01653832942247391 171811.64178536087274551, 171806.50108232349157333 171811.20914536342024803, 171801.84252232313156128 171816.64696936681866646, 171798.38581831753253937 171820.68191336840391159, 171767.47471430152654648 171856.76376939192414284, 171767.35881029814481735 171856.89906539395451546, 171771.46146630495786667 171859.87231339514255524, 171777.14249030500650406 171863.9894334003329277, 171779.40213830769062042 171865.62706540152430534, 171783.0694023072719574 171860.27736939489841461, 171789.40066631138324738 171851.0414653904736042, 171790.78703431785106659 171849.01906538754701614, 171812.97858633100986481 171816.6465853676199913, 171809.78524232655763626 171813.96594536304473877, 171807.01653832942247391 171811.64178536087274551)))"
            )
        }
        self.sample_aligner.load_thematic_data(DictLoader(thematic_dict))
        # LOAD REFERENCE DICTIONARY
        reference_dict = {
            "ref_id_1": from_wkt(
                "POINT (171766.12778689494007267 171857.04121096828021109)"
            ),
            "ref_id_2": from_wkt(
                "POINT (171777.13617191879893653 171865.19089055553195067)"
            ),
        }
        # LOAD THEMATIC DICTIONARY
        self.sample_aligner.load_thematic_data(DictLoader(thematic_dict))
        # LOAD REFERENCE DICTIONARY
        self.sample_aligner.load_reference_data(DictLoader(reference_dict))

        series = np.arange(0, 310, 20, dtype=int) / 100
        # predict which relevant distances are interesting to propose as resulting
        # geometry
        prediction_result = self.sample_aligner.predict(
            relevant_distances=series,
        )
        self.assertEqual(len(prediction_result.results), len(thematic_dict))
        assert (
            prediction_result.results["theme_id"][0.0]["properties"][PREDICTION_COUNT]
            >= 1
        )

    def test_predictor_keeps_rd0_but_skips_unchanged_rd_gt_zero(self):
        # Seam test with a dummy aligner: the module-level names patched below
        # (brdr.predictor.coverage_ratio, determine_stability and
        # get_geometry_difference_metrics_from_processresults) are the seams the
        # predictor uses; update them together when the predictor is refactored.
        class _Feature:
            def __init__(self, geometry):
                self.geometry = geometry

        class _ProcessResultWrap:
            def __init__(self, results):
                self.results = results

        class _DummyAligner:
            def __init__(self):
                geom = from_wkt("POLYGON ((0 0, 0 1, 1 1, 1 0, 0 0))")
                self.thematic_data = type(
                    "T", (), {"features": {"id1": _Feature(geom)}}
                )()
                self.reference_data = type("R", (), {"union": geom})()
                self.diff_metric = None

            def process(
                self, thematic_ids=None, relevant_distances=None, processing_area=None
            ):
                out = {"id1": {}}
                for rd in relevant_distances:
                    out["id1"][rd] = {
                        "result": from_wkt("POLYGON ((0 0, 0 1, 1 1, 1 0, 0 0))"),
                        "result_diff": GeometryCollection(),
                        "properties": {},
                    }
                return _ProcessResultWrap(out)

        predictor = AlignerPredictor()
        aligner = _DummyAligner()

        def _fake_determine_stability(rd_prediction, diff_values):
            return {
                rd: {STABILITY: True, ZERO_STREAK: (0, 0, 0, 77.0)}
                for rd in rd_prediction
            }

        with patch("brdr.predictor.coverage_ratio", return_value=1.0):
            with patch(
                "brdr.predictor.determine_stability",
                side_effect=_fake_determine_stability,
            ):
                with patch(
                    "brdr.predictor.get_geometry_difference_metrics_from_processresults",
                    side_effect=lambda process_result, *_args, **_kwargs: {
                        rd: 0.0 for rd in process_result.keys()
                    },
                ):
                    result = predictor.predict(
                        aligner=aligner,
                        relevant_distances=[0.0, 1.0],
                        thematic_ids=["id1"],
                    )

        rd0_props = result.results["id1"][0.0]["properties"]
        rd1_props = result.results["id1"][1.0]["properties"]
        assert PREDICTION_SCORE in rd0_props
        assert PREDICTION_SCORE not in rd1_props
