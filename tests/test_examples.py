import json

import numpy as np
import pytest
from shapely.geometry import mapping, shape

from brdr.aligner import Aligner
from brdr.be.grb.enums import GRBType
from brdr.be.grb.loader import GRBActualLoader
from brdr.be.oe.loader import OnroerendErfgoedLoader
from brdr.configs import ProcessorConfig
from brdr.loader import DictLoader
from brdr.loader import GeoJsonLoader
from brdr.processor import AlignerGeometryProcessor
from tests.testdata.overlap import (
    GRB_MOCK_FEATURE_COUNT,
    move_to_grb_mock,
    overlapping_feature_collection,
)
from tests.testdata.responses import mercator_responses

# Regression #430: these examples used thematic data that did not overlap the
# mocked GRB parcels, so they aligned against nothing and asserted `True`. The
# thematic data is now moved onto the mocked parcels (tests/testdata/overlap.py)
# and the results are checked on their geometric properties.

OE_URI = "https://id.erfgoed.net/aanduidingsobjecten/131635"
OE_URL = (
    "https://www.mercator.vlaanderen.be/raadpleegdienstenmercatorpubliek/wfs"
    "?SERVICE=WFS&VERSION=2.0.0&REQUEST=GetFeature&TYPENAMES=ps:ps_aandobj"
    "&SRSNAME=http://www.opengis.net/def/crs/EPSG/0/31370"
    "&outputFormat=application/json&limit=10000"
    f"&CQL_FILTER=uri+IN+('{OE_URI}')"
)


def _mock_oe_thematic(requests_mock):
    """Serve the recorded OE aanduidingsobject, moved onto the mocked GRB parcels."""
    response = overlapping_feature_collection(mercator_responses.response1)
    requests_mock.add(requests_mock.GET, OE_URL, json=response, status=200)
    return shape(response["features"][0]["geometry"])


def _assert_aligned(result, thematic, rd):
    assert result.is_valid and not result.is_empty
    # The processor may overshoot rd by ~10% (0.804 at rd 0.8, 1.99 at rd 1.8 here).
    assert result.hausdorff_distance(thematic) <= rd * 1.25 + 1e-6


def _grb_requests(requests_mock):
    return [
        c.request.url
        for c in requests_mock.calls
        if "geo.api.vlaanderen.be" in c.request.url
    ]


@pytest.mark.usefixtures("callback_grb_response")
class TestExamples:

    def test_example_131635(self, requests_mock):
        expected = _mock_oe_thematic(requests_mock)
        aligner = Aligner(crs="EPSG:31370")
        loader = OnroerendErfgoedLoader([OE_URI], crs="EPSG:31370")
        aligner.load_thematic_data(loader)
        loader = GRBActualLoader(grb_type=GRBType.ADP, partition=1000, aligner=aligner)
        aligner.load_reference_data(loader)
        rel_dist = 2
        process_result = aligner.process(relevant_distances=[rel_dist])

        assert len(aligner.thematic_data.features) == 1
        assert len(aligner.reference_data.features) == GRB_MOCK_FEATURE_COUNT
        (results,) = process_result.results.values()
        assert list(results) == [rel_dist]
        result = results[rel_dist]["result"]
        _assert_aligned(result, expected, rel_dist)
        # the thematic geometry lies over the parcels, so aligning must change it
        assert not result.equals(expected)

    def test_example_combined_borders_adp_gbg(self, requests_mock):
        expected = _mock_oe_thematic(requests_mock)
        aligner = Aligner(crs="EPSG:31370")
        aligner.load_thematic_data(OnroerendErfgoedLoader([OE_URI], crs="EPSG:31370"))
        adp_loader = GRBActualLoader(
            grb_type=GRBType.ADP, partition=1000, aligner=aligner
        )
        gbg_loader = GRBActualLoader(
            grb_type=GRBType.GBG, partition=1000, aligner=aligner
        )

        adp_data = adp_loader.load_data()
        gbg_data = gbg_loader.load_data()
        # The mock serves the same body for every GRB collection, so check the
        # requests to prove both layers were asked for.
        urls = _grb_requests(requests_mock)
        assert any("/collections/ADP/items" in u for u in urls)
        assert any("/collections/GBG/items" in u for u in urls)

        dict_ref = {}
        for ref_id, f in adp_data.features.items():
            dict_ref[ref_id] = f.geometry
        for ref_id, f in gbg_data.features.items():
            dict_ref[ref_id] = f.geometry
        assert set(dict_ref) == set(adp_data.features) | set(gbg_data.features)
        assert len(dict_ref) >= GRB_MOCK_FEATURE_COUNT

        aligner.load_reference_data(DictLoader(dict_ref))

        rel_dist = 2
        process_result = aligner.process(relevant_distances=[rel_dist])
        (results,) = process_result.results.values()
        result = results[rel_dist]["result"]
        _assert_aligned(result, expected, rel_dist)
        observation = aligner.compare_to_reference(result)
        assert observation["area"] == pytest.approx(result.area, abs=0.01)
        # the aligned geometry is covered by the reference parcels
        assert observation["reference_features"]
        assert set(observation["reference_features"]) <= set(dict_ref)

    def test_example_multipolygon(self):

        testdata = {
            "type": "FeatureCollection",
            "name": "themelayer",
            "crs": {
                "type": "name",
                "properties": {"name": "urn:ogc:def:crs:EPSG::31370"},
            },
            "features": [
                {
                    "type": "Feature",
                    "properties": {"id": 600, "theme_identifier": "600"},
                    "geometry": {
                        "type": "MultiPolygon",
                        "coordinates": [
                            [
                                [
                                    [172907.478557254769839, 171306.329770992975682],
                                    [172907.423273425694788, 171307.187050310545601],
                                    [172907.258293797436636, 171308.030809821182629],
                                    [172906.986220197344664, 171308.847742933343397],
                                    [172906.611343388562091, 171309.62496612383984],
                                    [172906.139575402339688, 171310.350222118664533],
                                    [172905.578356301615713, 171311.012073197518475],
                                    [172904.936536846886156, 171311.600081573560601],
                                    [172904.224238914379384, 171312.104974003392272],
                                    [172903.452695867919829, 171312.518788031826261],
                                    [172902.634075402340386, 171312.834997564437799],
                                    [172901.781287651334424, 171313.048615787964081],
                                    [172900.907781587186037, 171313.156273815431632],
                                    [172900.027332922356436, 171313.156273815431632],
                                    [172899.153826858208049, 171313.048615787964081],
                                    [172898.301039107202087, 171312.834997564437799],
                                    [172897.482418641622644, 171312.518788031826261],
                                    [172896.710875595163088, 171312.104974003392272],
                                    [172895.998577662656317, 171311.600081573560601],
                                    [172895.356758207926759, 171311.012073197518475],
                                    [172894.795539107202785, 171310.350222118664533],
                                    [172894.323771120980382, 171309.62496612383984],
                                    [172893.948894312197808, 171308.847742933343397],
                                    [172893.676820712105837, 171308.030809821182629],
                                    [172893.511841083847685, 171307.187050310545601],
                                    [172893.456557254772633, 171306.329770992975682],
                                    [172893.511841083847685, 171305.472491675405763],
                                    [172893.676820712105837, 171304.628732164768735],
                                    [172893.948894312197808, 171303.811799052607967],
                                    [172894.323771120980382, 171303.034575862111524],
                                    [172894.795539107202785, 171302.309319867286831],
                                    [172895.356758207926759, 171301.647468788432889],
                                    [172895.998577662656317, 171301.059460412390763],
                                    [172896.710875595163088, 171300.554567982559092],
                                    [172897.482418641622644, 171300.140753954125103],
                                    [172898.301039107202087, 171299.824544421513565],
                                    [172899.153826858208049, 171299.610926197987283],
                                    [172900.027332922356436, 171299.503268170519732],
                                    [172900.907781587186037, 171299.503268170519732],
                                    [172901.781287651334424, 171299.610926197987283],
                                    [172902.634075402340386, 171299.824544421513565],
                                    [172903.452695867919829, 171300.140753954125103],
                                    [172904.224238914379384, 171300.554567982559092],
                                    [172904.936536846886156, 171301.059460412390763],
                                    [172905.578356301615713, 171301.647468788432889],
                                    [172906.139575402339688, 171302.309319867286831],
                                    [172906.611343388562091, 171303.034575862111524],
                                    [172906.986220197344664, 171303.811799052607967],
                                    [172907.258293797436636, 171304.628732164768735],
                                    [172907.423273425694788, 171305.472491675405763],
                                    [172907.478557254769839, 171306.329770992975682],
                                ]
                            ],
                            [
                                [
                                    [172859.258396949415328, 171379.685496183810756],
                                    [172893.114885499031516, 171367.032061069301562],
                                    [172879.777480918884976, 171334.201526718155947],
                                    [172847.630916033376707, 171347.025954199081752],
                                    [172859.258396949415328, 171379.685496183810756],
                                ]
                            ],
                            [
                                [
                                    [172908.846183208952425, 171363.954198473889846],
                                    [172929.536259544838686, 171356.259541985346004],
                                    [172926.116412216593744, 171336.766412214346929],
                                    [172902.177480918879155, 171346.341984733415302],
                                    [172908.846183208952425, 171363.954198473889846],
                                ]
                            ],
                            [
                                [
                                    [172911.411068705143407, 171403.96641221435857],
                                    [172908.846183208952425, 171402.598473283054773],
                                    [172908.333206109731691, 171398.323664122755872],
                                    [172910.214122140256222, 171395.75877862656489],
                                    [172915.172900766221574, 171395.929770992981503],
                                    [172918.592748094466515, 171399.007633588393219],
                                    [172917.908778628800064, 171401.914503817417426],
                                    [172915.685877865442308, 171404.308396947191795],
                                    [172912.608015270030592, 171404.992366412829142],
                                    [172911.411068705143407, 171403.96641221435857],
                                ]
                            ],
                        ],
                    },
                }
            ],
        }

        # the recorded geometry lies elsewhere: move it onto the mocked parcels
        testdata["features"][0]["geometry"] = json.loads(
            json.dumps(
                mapping(move_to_grb_mock(shape(testdata["features"][0]["geometry"])))
            )
        )

        aligner0 = Aligner(crs="EPSG:31370")
        # Load thematic data
        aligner0.load_thematic_data(
            GeoJsonLoader(data=testdata, id_property="theme_identifier")
        )
        dict_thematic = {
            key: feat.geometry for key, feat in aligner0.thematic_data.features.items()
        }

        # use current ADP parcels (ADP = administrative parcels)
        config = ProcessorConfig()
        config.multi_as_single_modus = True
        processor = AlignerGeometryProcessor(config=config)
        aligner = Aligner(crs="EPSG:31370", processor=processor)
        aligner.load_thematic_data(DictLoader(dict_thematic))
        aligner.load_reference_data(
            GRBActualLoader(grb_type=GRBType.ADP, partition=1000, aligner=aligner)
        )
        assert len(aligner.reference_data.features) == GRB_MOCK_FEATURE_COUNT

        aligner_result = aligner.predict()

        assert list(aligner_result.results) == ["600"]
        thematic = dict_thematic["600"]
        for rd, process_results in aligner_result.results["600"].items():
            _assert_aligned(process_results["result"], thematic, rd)
        fc = aligner_result.to_geojson(aligner, include_metadata=False)
        assert fc["type"] == "FeatureCollection"
        assert len(fc["features"]) > 0
        for feature in fc["features"]:
            geom = shape(feature["geometry"])
            assert geom.is_valid and not geom.is_empty

    def test_example_wanted_changes(self, requests_mock):
        expected = _mock_oe_thematic(requests_mock)
        aligner = Aligner(crs="EPSG:31370")
        aligner.load_thematic_data(OnroerendErfgoedLoader([OE_URI], crs="EPSG:31370"))
        aligner.load_reference_data(
            GRBActualLoader(grb_type=GRBType.ADP, partition=1000, aligner=aligner)
        )

        # Example how to use a series (for histogram)
        series = np.arange(0, 310, 10, dtype=int) / 100
        process_result = aligner.process(relevant_distances=series)
        resulting_areas = aligner.get_difference_metrics_for_thematic_data(
            process_result.results, aligner.thematic_data
        )

        (diffs,) = resulting_areas.values()
        assert len(diffs) == len(series)
        # at rd 0 nothing is changed; with a larger rd the geometry does change
        assert diffs[0.0] == 0
        assert max(diffs.values()) > 0
        (results,) = process_result.results.values()
        for rd, process_results in results.items():
            _assert_aligned(process_results["result"], expected, rd)

    def test_example_predictor(self, requests_mock):
        expected = _mock_oe_thematic(requests_mock)
        aligner = Aligner(crs="EPSG:31370")
        aligner.load_thematic_data(OnroerendErfgoedLoader([OE_URI], crs="EPSG:31370"))
        aligner.load_reference_data(
            GRBActualLoader(aligner=aligner, grb_type=GRBType.GBG, partition=1000)
        )
        series = np.arange(0, 300, 10, dtype=int) / 100
        # predict which relevant distances are interesting to propose as resulting
        # geometry
        prediction_result = aligner.predict(series)

        (predictions,) = prediction_result.results.values()
        assert predictions
        assert set(predictions) <= set(series)
        for rd, process_results in predictions.items():
            _assert_aligned(process_results["result"], expected, rd)
