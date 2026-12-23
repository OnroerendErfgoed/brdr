import json

import numpy as np
import pytest
from shapely import to_geojson
from shapely.geometry import shape

from brdr.aligner import Aligner
from brdr.be.grb.enums import GRBType
from brdr.be.grb.loader import GRBActualLoader
from brdr.configs import ProcessorConfig
from brdr.enums import DiffMetric
from brdr.enums import OpenDomainStrategy
from brdr.loader import DictLoader
from brdr.processor import AlignerGeometryProcessor
from tests.testdata.overlap import GRB_MOCK_FEATURE_COUNT, move_to_grb_mock


@pytest.mark.usefixtures("callback_grb_response")
def test_webservice_inventaris_brdr_integration():
    """
    Code used in inventaris-webservice for brdr-integration

    Regression #430: the contour did not overlap the mocked GRB parcels and only
    the lengths of the result dicts were checked. It is moved onto the mock now.
    """
    contour = {
        "type": "MultiPolygon",
        "coordinates": [
            [
                [
                    [174647.924166895216331, 170964.980246312363306],
                    [174693.204879119351972, 170943.531487890402786],
                    [174696.382472959638108, 170930.82111252922914],
                    [174678.905706838035258, 170901.428369506524177],
                    [174660.634542256389977, 170861.708446502889274],
                    [174641.56897921464406, 170820.399726579111302],
                    [174593.905071610264713, 170839.46528962085722],
                    [174614.559431572153699, 170881.568408004706725],
                    [174628.064205393398879, 170926.054721768799936],
                    [174647.924166895216331, 170964.980246312363306],
                ]
            ]
        ],
    }
    referentielaag_type = GRBType.ADP

    config = ProcessorConfig(
        area_limit=100000, od_strategy=OpenDomainStrategy.SNAP_INNER_SIDE
    )
    processor = AlignerGeometryProcessor(config)
    aligner = Aligner(crs="EPSG:31370", processor=processor)

    geometry = move_to_grb_mock(shape(contour))

    aligner.load_thematic_data(DictLoader({"input_id": geometry}))
    aligner.load_reference_data(
        GRBActualLoader(grb_type=referentielaag_type, partition=1000, aligner=aligner)
    )
    assert len(aligner.reference_data.features) == GRB_MOCK_FEATURE_COUNT

    series = np.arange(0, 61, 1, dtype=float) / 10

    process_result = aligner.process(relevant_distances=series)
    dict_diffs = aligner.get_difference_metrics_for_thematic_data(
        process_result.results,
        aligner.thematic_data,
        DiffMetric.SYMMETRICAL_AREA_CHANGE,
    )

    dict_diffs = dict_diffs["input_id"]
    serial_dict = {}
    dict_results = process_result.results["input_id"]
    for rel_dist, _process_results in dict_results.items():
        serial_dict[rel_dist] = {
            "result": json.loads(to_geojson(dict_results[rel_dist]["result"])),
            "result_diff_min": json.loads(
                to_geojson(dict_results[rel_dist]["result_diff_min"])
            ),
            "result_diff_plus": json.loads(
                to_geojson(dict_results[rel_dist]["result_diff_plus"])
            ),
        }

    # one result and one metric per requested distance
    assert sorted(serial_dict) == pytest.approx(sorted(series))
    assert sorted(dict_diffs) == pytest.approx(sorted(series))
    for rel_dist, serial in serial_dict.items():
        result = shape(serial["result"])
        # serialised result survives the GeoJSON round trip unchanged
        assert result.equals_exact(dict_results[rel_dist]["result"], 1e-6)
        assert result.is_valid and not result.is_empty
        assert result.hausdorff_distance(geometry) <= rel_dist * 1.25 + 1e-6
        assert dict_diffs[rel_dist] >= 0
    # nothing changes at distance 0, and a larger distance does change the geometry
    assert dict_diffs[0.0] == 0
    assert max(dict_diffs.values()) > 0
