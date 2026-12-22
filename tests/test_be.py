import unittest

import pytest

from shapely import hausdorff_distance

from brdr.aligner import Aligner
from brdr.be.be import BeCadastralParcelLoader
from brdr.geometry_utils import geom_from_wkt
from brdr.loader import DictLoader


class TestBe(unittest.TestCase):
    @pytest.mark.usefixtures("mock_be_cadastral_responses")
    def test_be_cadastralloader(self):
        # CREATE AN ALIGNER
        aligner = Aligner(crs="EPSG:3812")
        # ADD A THEMATIC POLYGON ( a building-draft) TO THEMATIC DICTIONARY and LOAD into Aligner
        id = "my_countour_id"
        thematic_dict = {
            id: geom_from_wkt(
                "POLYGON ((672875.34840881277341396 671536.28253797488287091, 672920.61456579703371972 671524.15767449699342251, 672897.17316307302098721 671459.49173594801686704, 672859.7208069966873154 671472.15548224712256342, 672875.34840881277341396 671536.28253797488287091))"
            )
        }

        loader = DictLoader(data_dict=thematic_dict)
        aligner.load_thematic_data(loader)

        # Use BeCadastralParcel for the reference data
        loader = BeCadastralParcelLoader(aligner=aligner, service="wfs")
        aligner.load_reference_data(loader)
        # EXECUTE THE ALIGNMENT
        relevant_distance = 5
        aligner_result = aligner.process(relevant_distances=[relevant_distance])
        process_results = aligner_result.get_results(aligner=aligner)
        # PRINT RESULTS IN WKT
        # print("result: " + process_results[id][relevant_distance]["result"].wkt)
        # print(
        #     "added area: "
        #     + process_results[id][relevant_distance]["result_diff_plus"].wkt
        # )
        # print(
        #     "removed area: "
        #     + process_results[id][relevant_distance]["result_diff_min"].wkt
        # )
        # The old `len(result) == 9` counted the keys of the result dict and said
        # nothing about the loader. Check the loader's output and the alignment.
        assert len(aligner.reference_data.features) == 13  # be_cadastral.xml
        assert "24434F0211/00W006" in aligner.reference_data.features  # CaPaKey as id
        result = process_results[id][relevant_distance]["result"]
        assert result.geom_type == "Polygon" and result.is_valid
        assert not result.is_empty
        # aligned within the relevant distance of the input
        assert hausdorff_distance(result, thematic_dict[id]) <= relevant_distance
