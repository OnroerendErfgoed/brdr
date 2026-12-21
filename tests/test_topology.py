import unittest
from unittest.mock import patch

import pytest
from shapely.geometry import GeometryCollection
from shapely.geometry import LineString
from shapely.geometry import MultiLineString
from shapely.geometry import Polygon
from shapely import from_wkt
from shapely.ops import unary_union

from brdr.aligner import Aligner
from brdr.be.grb.enums import GRBType
from brdr.be.grb.loader import GRBActualLoader
from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import ProcessRemark
from brdr.enums import SnapStrategy
from brdr.geometry_utils import safe_difference
from brdr.geometry_utils import safe_equals
from brdr.loader import DictLoader
from brdr.loader import GeoJsonLoader
from brdr.processor import NetworkGeometryProcessor
from brdr.processor import TopologyProcessor
from brdr.topo_utils import _dissolve_topo
from brdr.topo_utils import _generate_topo
from brdr.topo_utils import _resolve_crossing_arcs
from brdr.topo_utils import _resolve_node


class TestTopology(unittest.TestCase):
    def setUp(self):
        # Create a sample geometry for testing
        self.sample_aligner = Aligner(crs="EPSG:31370")
        self.sample_geom = Polygon([(0, 0), (0, 10), (10, 10), (10, 0)])

    @pytest.mark.usefixtures("callback_grb_response")
    def test_topology(self):
        """
        Test if parameter preserve_topology is working"""
        # Initiate an Aligner
        geojson = {
            "type": "FeatureCollection",
            "name": "two",
            "crs": {
                "type": "name",
                "properties": {"name": "urn:ogc:def:crs:EPSG::31370"},
            },
            "features": [
                {
                    "type": "Feature",
                    "properties": {
                        "OIDN": 5763414,
                        "UIDN": 15089212,
                        "VERSIE": 1,
                        "BEGINDATUM": "2021-05-16",
                        "VERSDATUM": "2021-05-16",
                        "EINDDATUM": "2024-02-05",
                        "CAPAKEY": "24126B0049/00Z000",
                        "CANU": "49Z",
                        "FISCDATUM": "2022-01-01",
                        "BHRDR": 2,
                        "LBLBHRDR": "AAPD",
                        "NISCODE": "24062",
                        "BGNINV": 11,
                        "LBLBGNINV": "adpupdate",
                        "EINDINV": 11,
                        "LBLEINDINV": "adpupdate",
                        "BEWERK": 1,
                        "LBLBEWERK": "verwijderd",
                        "LENGTE": 117.62,
                        "OPPERVL": 398.32,
                    },
                    "geometry": {
                        "type": "MultiPolygon",
                        "coordinates": [
                            [
                                [
                                    [174193.075163975358009, 179501.127230677753687],
                                    [174193.069019973278046, 179501.100158676505089],
                                    [174183.54901996999979, 179504.310078680515289],
                                    [174184.360603965818882, 179506.715262681245804],
                                    [174192.349019974470139, 179530.390142697840929],
                                    [174197.229019977152348, 179552.460094712674618],
                                    [174199.52905198186636, 179551.690110713243484],
                                    [174204.018971979618073, 179550.170110709965229],
                                    [174196.94549997895956, 179518.199998687952757],
                                    [174196.899035975337029, 179517.990142688155174],
                                    [174193.623707972466946, 179503.546174678951502],
                                    [174193.075163975358009, 179501.127230677753687],
                                ]
                            ]
                        ],
                    },
                },
                {
                    "type": "Feature",
                    "properties": {
                        "OIDN": 3322239,
                        "UIDN": 15109808,
                        "VERSIE": 3,
                        "BEGINDATUM": "2011-12-08",
                        "VERSDATUM": "2021-05-16",
                        "EINDDATUM": "2024-02-06",
                        "CAPAKEY": "24126B0056/00F000",
                        "CANU": "56F",
                        "FISCDATUM": "2022-01-01",
                        "BHRDR": 2,
                        "LBLBHRDR": "AAPD",
                        "NISCODE": "24062",
                        "BGNINV": 11,
                        "LBLBGNINV": "adpupdate",
                        "EINDINV": 11,
                        "LBLEINDINV": "adpupdate",
                        "BEWERK": 3,
                        "LBLBEWERK": "geometriewijziging, niet beduidend",
                        "LENGTE": 290.35,
                        "OPPERVL": 2313.54,
                    },
                    "geometry": {
                        "type": "MultiPolygon",
                        "coordinates": [
                            [
                                [
                                    [174245.362332008779049, 179581.87654273211956],
                                    [174239.231516011059284, 179554.011070713400841],
                                    [174227.245403997600079, 179557.761854715645313],
                                    [174219.442075990140438, 179560.203838717192411],
                                    [174210.462427988648415, 179520.346942689269781],
                                    [174206.717275984585285, 179509.097086682915688],
                                    [174204.78287598490715, 179503.286270678043365],
                                    [174202.223963983356953, 179497.917822673916817],
                                    [174202.209243983030319, 179497.886910676956177],
                                    [174193.069019973278046, 179501.100158676505089],
                                    [174193.075163975358009, 179501.127230677753687],
                                    [174193.623707972466946, 179503.546174678951502],
                                    [174196.899035975337029, 179517.990142688155174],
                                    [174196.94549997895956, 179518.199998687952757],
                                    [174204.018971979618073, 179550.170110709965229],
                                    [174207.168987981975079, 179564.370046719908714],
                                    [174200.35887598246336, 179566.609854724258184],
                                    [174188.40898796916008, 179570.540030725300312],
                                    [174193.813019976019859, 179598.002366743981838],
                                    [174245.362332008779049, 179581.87654273211956],
                                ]
                            ]
                        ],
                    },
                },
            ],
        }

        processor = TopologyProcessor(config=ProcessorConfig(), feedback=None)
        aligner = Aligner(crs="EPSG:31370", processor=processor)
        loader = GeoJsonLoader(data=geojson, id_property="CAPAKEY")
        aligner.load_thematic_data(loader)
        aligner.load_reference_data(
            GRBActualLoader(grb_type=GRBType.ADP, partition=1000, aligner=aligner)
        )
        relevant_distance = 2
        aligner_result = aligner.process(relevant_distances=[relevant_distance])

        self.assertEqual(len(aligner_result.results), 2)
        dict_predictions_evaluated = aligner.evaluate()
        print(dict_predictions_evaluated)

    def test_topology_processor_duplicate_wkb_is_disambiguated_via_thematic_id(self):
        processor = TopologyProcessor(config=ProcessorConfig(), feedback=None)
        aligner = Aligner(crs="EPSG:31370", processor=processor)
        poly = Polygon([(0, 0), (0, 10), (10, 10), (10, 0)])
        thematic = {"a": poly, "b": poly}
        reference = {"r1": poly}
        aligner.load_thematic_data(DictLoader(thematic))
        aligner.load_reference_data(DictLoader(reference))

        result = aligner.process([1.0])
        assert len(result.results) == 2
        assert "a" in result.results
        assert "b" in result.results

    def test_topology_processor_duplicate_wkb_without_thematic_id_raises(self):
        processor = TopologyProcessor(config=ProcessorConfig(), feedback=None)
        aligner = Aligner(crs="EPSG:31370")
        poly = Polygon([(0, 0), (0, 10), (10, 10), (10, 0)])
        thematic = {"a": poly, "b": poly}
        reference = {"r1": poly}
        aligner.load_thematic_data(DictLoader(thematic))
        aligner.load_reference_data(DictLoader(reference))

        with self.assertRaises(ValueError):
            processor.process(
                input_geometry=poly,
                reference_data=aligner.reference_data,
                mitre_limit=2,
                correction_distance=0.01,
                relevant_distance=1.0,
                thematic_data=aligner.thematic_data,
            )

    def test_dissolve_topo_does_not_swallow_unexpected_runtime_error(self):
        aligner = Aligner(crs="EPSG:31370")
        poly = Polygon([(0, 0), (0, 10), (10, 10), (10, 0)])
        aligner.load_thematic_data(DictLoader({"a": poly}))
        thematic_geometries_to_process, topo = _generate_topo(aligner.thematic_data)
        arc_id = next(iter(thematic_geometries_to_process.keys()))
        process_results = {arc_id: {1.0: {"result": LineString([(0, 0), (10, 0)])}}}

        with patch(
            "brdr.topo_utils.longest_linestring_from_multilinestring",
            side_effect=RuntimeError("boom"),
        ):
            with self.assertRaises(RuntimeError):
                _dissolve_topo(
                    "a",
                    process_results,
                    poly,
                    thematic_geometries_to_process,
                    topo,
                    1.0,
                )

    def test_dissolve_topo_keeps_original_arc_for_empty_result(self):
        # An arc that is processed to an empty geometry (seen on real data as
        # an empty GeometryCollection) falls back to the original arc instead
        # of failing on .coords.
        from shapely import GeometryCollection

        aligner = Aligner(crs="EPSG:31370")
        poly = Polygon([(0, 0), (0, 10), (10, 10), (10, 0)])
        aligner.load_thematic_data(DictLoader({"a": poly}))
        thematic_geometries_to_process, topo = _generate_topo(aligner.thematic_data)
        process_results = {
            arc_id: {1.0: {"result": GeometryCollection()}}
            for arc_id in thematic_geometries_to_process
        }
        result = _dissolve_topo(
            "a", process_results, poly, thematic_geometries_to_process, topo, 1.0
        )
        self.assertTrue(safe_equals(result["result"], poly))
        # The fallback is reported, not only logged (#204)
        self.assertEqual(
            result["properties"][REMARK_FIELD_NAME],
            [ProcessRemark.TOPOLOGY_ARC_ORIGINAL_RETURNED],
        )

    def test_topology_arc_cache_invalidates_on_config_change(self):
        processor = TopologyProcessor(config=ProcessorConfig(), feedback=None)
        aligner = Aligner(crs="EPSG:31370")
        poly = Polygon([(0, 0), (0, 10), (10, 10), (10, 0)])
        aligner.load_thematic_data(DictLoader({"a": poly}))
        aligner.load_reference_data(DictLoader({"r1": poly}))

        with patch.object(
            NetworkGeometryProcessor,
            "process",
            autospec=True,
            wraps=NetworkGeometryProcessor.process,
        ) as mocked:
            # First run fills arc cache.
            processor.process(
                input_geometry=poly,
                thematic_id="a",
                reference_data=aligner.reference_data,
                mitre_limit=aligner.mitre_limit,
                correction_distance=aligner.correction_distance,
                relevant_distance=1.0,
                thematic_data=aligner.thematic_data,
            )
            calls_after_first = mocked.call_count
            assert calls_after_first > 0

            # Second identical run reuses cache.
            processor.process(
                input_geometry=poly,
                thematic_id="a",
                reference_data=aligner.reference_data,
                mitre_limit=aligner.mitre_limit,
                correction_distance=aligner.correction_distance,
                relevant_distance=1.0,
                thematic_data=aligner.thematic_data,
            )
            assert mocked.call_count == calls_after_first

            # Mutating behavior-driving config should invalidate cache key.
            processor.config.snap_strategy = SnapStrategy.NO_PREFERENCE
            processor.process(
                input_geometry=poly,
                thematic_id="a",
                reference_data=aligner.reference_data,
                mitre_limit=aligner.mitre_limit,
                correction_distance=aligner.correction_distance,
                relevant_distance=1.0,
                thematic_data=aligner.thematic_data,
            )
            assert mocked.call_count > calls_after_first

    def test_topology_processor_with_processing_area_no_overlap_returns_unchanged(self):
        processor = TopologyProcessor(config=ProcessorConfig(), feedback=None)
        aligner = Aligner(crs="EPSG:31370", processor=processor)
        thematic_geom = from_wkt("LINESTRING (0 0, 10 0)")
        thematic = {"t1": thematic_geom}
        reference = {"r1": from_wkt("LINESTRING (0 1, 10 1)")}
        scope = from_wkt("POLYGON ((20 20, 20 21, 21 21, 21 20, 20 20))")
        aligner.load_thematic_data(DictLoader(thematic))
        aligner.load_reference_data(DictLoader(reference))

        pr = aligner.process([1], processing_area=scope).results["t1"][1]
        assert safe_equals(pr["result"], thematic_geom)
        assert ProcessRemark.RESULT_UNCHANGED in pr["properties"].get(
            REMARK_FIELD_NAME, []
        )

    def test_topology_processor_with_processing_area_partial_only_changes_inside_scope(
        self,
    ):
        processor = TopologyProcessor(config=ProcessorConfig(), feedback=None)
        aligner = Aligner(crs="EPSG:31370", processor=processor)
        thematic_geom = from_wkt("POLYGON ((0 0, 0 6, 6 6, 6 0, 0 0))")
        thematic = {"t1": thematic_geom}
        reference = {"r1": from_wkt("POLYGON ((0 1, 0 7, 7 7, 7 1, 0 1))")}
        scope = from_wkt("POLYGON ((0 0, 0 6, 3 6, 3 0, 0 0))")
        aligner.load_thematic_data(DictLoader(thematic))
        aligner.load_reference_data(DictLoader(reference))

        result = aligner.process([1], processing_area=scope).results["t1"][1]["result"]
        outside = safe_difference(result, scope)
        expected_outside = safe_difference(thematic_geom, scope)

        assert not result.is_empty
        # Unchanged up to numerical noise: the seam is cleaned with buffers
        # (as in the post-processing), which recomputes the coordinates.
        assert outside.symmetric_difference(expected_outside).area < 1e-6

    def test_topology_processor_line_processing_area_partial_outside_contains_original_outside(
        self,
    ):
        processor = TopologyProcessor(config=ProcessorConfig(), feedback=None)
        aligner = Aligner(crs="EPSG:31370", processor=processor)
        thematic_geom = from_wkt("LINESTRING (0 0, 10 0)")
        thematic = {"t1": thematic_geom}
        reference = {"r1": from_wkt("LINESTRING (0 1, 10 1)")}
        scope = from_wkt("POLYGON ((0 -1, 0 2, 5 2, 5 -1, 0 -1))")
        aligner.load_thematic_data(DictLoader(thematic))
        aligner.load_reference_data(DictLoader(reference))

        result = aligner.process([1], processing_area=scope).results["t1"][1]["result"]
        outside = safe_difference(result, scope)
        expected_outside = safe_difference(thematic_geom, scope)

        assert not result.is_empty
        assert safe_equals(outside, expected_outside)

    def test_topology_processor_aligns_shared_arc_used_in_reverse(self):
        # A uses the shared border at x=10 in reverse (TopoJSON ~index): it
        # must be aligned for A too, so both neighbours share x=10.5.
        aligner = Aligner(
            crs="EPSG:31370", processor=TopologyProcessor(ProcessorConfig())
        )
        aligner.load_thematic_data(
            DictLoader(
                {
                    "A": Polygon([(0, 0), (10, 0), (10, 10), (0, 10)]),
                    "B": Polygon([(10, 0), (20, 0), (20, 10), (10, 10)]),
                }
            )
        )
        aligner.load_reference_data(
            DictLoader(
                {
                    "RA": Polygon([(0, 0), (10.5, 0), (10.5, 10), (0, 10)]),
                    "RB": Polygon([(10.5, 0), (20, 0), (20, 10), (10.5, 10)]),
                }
            )
        )
        results = aligner.process(relevant_distances=[1.0]).results
        result_a = results["A"][1.0]["result"]
        result_b = results["B"][1.0]["result"]

        assert result_a.geom_type == "Polygon"
        assert result_a.area == pytest.approx(105.0)
        assert result_b.area == pytest.approx(95.0)
        assert result_a.intersection(result_b).area == pytest.approx(0.0)


# --- #204: topology between neighbouring thematic features -------------------

_SQUARE_A = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
_SQUARE_B = Polygon([(10, 0), (20, 0), (20, 10), (10, 10)])
_SHARED_BORDER = LineString([(10, 0), (10, 10)])


def _align_neighbours_with_shared_arc_result(shared_arc_result):
    """
    Align the neighbours A|B (shared border x=10) to a reference equal to
    themselves, with the aligned line of the shared arc replaced by
    ``shared_arc_result``. The other arcs are aligned as usual (unchanged).
    """
    real_process = NetworkGeometryProcessor.process

    def fake_process(self, **kwargs):
        if kwargs["input_geometry"].equals(_SHARED_BORDER):
            return {"result": shared_arc_result}
        return real_process(self, **kwargs)

    aligner = Aligner(crs="EPSG:31370", processor=TopologyProcessor(ProcessorConfig()))
    aligner.load_thematic_data(DictLoader({"A": _SQUARE_A, "B": _SQUARE_B}))
    aligner.load_reference_data(DictLoader({"RA": _SQUARE_A, "RB": _SQUARE_B}))
    with patch.object(
        NetworkGeometryProcessor, "process", autospec=True, side_effect=fake_process
    ):
        results = aligner.process(relevant_distances=[1.0]).results
    return results["A"][1.0], results["B"][1.0]


def _remarks(process_result):
    return process_result["properties"].get(REMARK_FIELD_NAME, [])


def test_topology_shared_arc_aligned_to_multilinestring_uses_longest_line():
    # Documented behaviour: of a MultiLineString only the longest line is
    # used; the shared arc is aligned once, so both neighbours use the same
    # line and stay free of gaps and overlaps.
    bent_border = LineString([(10, 0), (10.5, 5), (10, 10)])
    dangle = LineString([(10.5, 5), (11, 5)])
    result_a, result_b = _align_neighbours_with_shared_arc_result(
        MultiLineString([bent_border, dangle])
    )
    geom_a, geom_b = result_a["result"], result_b["result"]

    for geom in (geom_a, geom_b):
        assert geom.geom_type == "Polygon"
        assert geom.is_valid
    assert geom_a.area == pytest.approx(102.5)
    assert geom_b.area == pytest.approx(97.5)
    assert geom_a.intersection(geom_b).area == pytest.approx(0.0)
    assert geom_a.union(geom_b).area == pytest.approx(200.0)
    assert safe_equals(
        geom_a.boundary.intersection(geom_b.boundary).normalize(),
        bent_border.normalize(),
    )
    for result in (result_a, result_b):
        assert ProcessRemark.TOPOLOGY_ARC_ORIGINAL_RETURNED not in _remarks(result)


def test_topology_arc_fallback_is_a_process_remark():
    # A shared arc without a usable aligned line keeps its original geometry,
    # for both neighbours, and both results say so in a remark.
    result_a, result_b = _align_neighbours_with_shared_arc_result(GeometryCollection())

    assert safe_equals(result_a["result"], _SQUARE_A)
    assert safe_equals(result_b["result"], _SQUARE_B)
    for result in (result_a, result_b):
        assert ProcessRemark.TOPOLOGY_ARC_ORIGINAL_RETURNED in _remarks(result)


def test_topology_three_neighbours_share_junction_without_gaps_or_overlaps():
    # T-junction: A | B / C, with the reference junction within
    # relevant_distance of the thematic one.
    thematic = {
        "A": Polygon([(0, 0), (10, 0), (10, 10), (0, 10)]),
        "B": Polygon([(10, 0), (20, 0), (20, 5), (10, 5)]),
        "C": Polygon([(10, 5), (20, 5), (20, 10), (10, 10)]),
    }
    reference = {
        "RA": Polygon([(0, 0), (10.4, 0), (10.4, 10), (0, 10)]),
        "RB": Polygon([(10.4, 0), (20, 0), (20, 5.3), (10.4, 5.3)]),
        "RC": Polygon([(10.4, 5.3), (20, 5.3), (20, 10), (10.4, 10)]),
    }
    aligner = Aligner(crs="EPSG:31370", processor=TopologyProcessor(ProcessorConfig()))
    aligner.load_thematic_data(DictLoader(thematic))
    aligner.load_reference_data(DictLoader(reference))
    results = aligner.process(relevant_distances=[1.0]).results
    geoms = {key: results[key][1.0]["result"] for key in thematic}

    for key, geom in geoms.items():
        assert geom.geom_type == "Polygon", key
        assert geom.is_valid, key
        assert geom.symmetric_difference(reference["R" + key]).area < 1e-6, key
    keys = sorted(geoms)
    for i, key in enumerate(keys):
        for other in keys[i + 1 :]:
            assert geoms[key].intersection(geoms[other]).area == pytest.approx(0.0)


def test_dissolve_topo_overshooting_shared_arc_gives_valid_polygons():
    # The original #204 TODO: manipulate the TopoJSON so that the shared arc
    # protrudes beyond both of its nodes.
    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(DictLoader({"A": _SQUARE_A, "B": _SQUARE_B}))
    arcs, topo = _generate_topo(aligner.thematic_data)
    process_results = {
        arc_id: {
            1.0: {
                "result": (
                    LineString([(10, -1), (10, 11)])
                    if arc.equals(_SHARED_BORDER)
                    else arc
                )
            }
        }
        for arc_id, arc in arcs.items()
    }
    for key, geom in (("A", _SQUARE_A), ("B", _SQUARE_B)):
        result = _dissolve_topo(key, process_results, geom, arcs, topo, 1.0)
        # No spikes: a polygon, not a polygon plus the protruding lines
        assert result["result"].geom_type == "Polygon"
        assert result["result"].is_valid


@pytest.mark.parametrize(
    "thematic, reference",
    [
        pytest.param(
            {
                "A": "POLYGON ((0 0, 11.7 0, 11.8 10, 0 10, 0 0))",
                "B": "POLYGON ((11.7 0, 20 0, 20 10, 11.8 10, 11.7 0))",
            },
            {
                "RA": "POLYGON ((0.6 -0.7, 11 -0.7, 10.3 9.3, 0.6 9.3, 0.6 -0.7))",
                "RB": "POLYGON ((11 -0.7, 20.6 -0.7, 20.6 9.3, 10.3 9.3, 11 -0.7))",
            },
            id="inconsistent-junction-node",
        ),
        pytest.param(
            {
                "A": "POLYGON ((0 0, 8.5 0, 11.4 10, 0 10, 0 0))",
                "B": "POLYGON ((8.5 0, 20 0, 20 10, 11.4 10, 8.5 0))",
            },
            {
                "RA": "POLYGON ((0.4 -0.4, 10.4 -0.4, 10.2 9.6, 0.4 9.6, 0.4 -0.4))",
                "RB": "POLYGON ((10.4 -0.4, 20.4 -0.4, 20.4 9.6, 10.2 9.6, 10.4 -0.4))",
            },
            id="arcs-share-reference-segment",
        ),
    ],
)
def test_topology_junction_far_from_reference_junction_gives_valid_polygons(
    thematic, reference
):
    # The thematic junction is farther than relevant_distance from the
    # reference junction.
    aligner = Aligner(crs="EPSG:31370", processor=TopologyProcessor(ProcessorConfig()))
    aligner.load_thematic_data(
        DictLoader({key: from_wkt(wkt) for key, wkt in thematic.items()})
    )
    aligner.load_reference_data(
        DictLoader({key: from_wkt(wkt) for key, wkt in reference.items()})
    )
    results = aligner.process(relevant_distances=[1.0]).results
    geom_a, geom_b = results["A"][1.0]["result"], results["B"][1.0]["result"]

    for geom in (geom_a, geom_b):
        assert geom.geom_type == "Polygon"
        assert geom.is_valid
    assert geom_a.intersection(geom_b).area == pytest.approx(0.0)
    assert geom_a.union(geom_b).area == pytest.approx(200.0)


def _align_topology(thematic, reference, relevant_distance):
    aligner = Aligner(crs="EPSG:31370", processor=TopologyProcessor(ProcessorConfig()))
    aligner.load_thematic_data(
        DictLoader({key: from_wkt(wkt) for key, wkt in thematic.items()})
    )
    aligner.load_reference_data(
        DictLoader({key: from_wkt(wkt) for key, wkt in reference.items()})
    )
    results = aligner.process(relevant_distances=[relevant_distance]).results
    return {key: res[relevant_distance]["result"] for key, res in results.items()}


def _assert_gapless_polygons(geoms, expected_area):
    for key, geom in geoms.items():
        assert geom.geom_type == "Polygon", key
        assert geom.is_valid, key
    keys = sorted(geoms)
    for i, key in enumerate(keys):
        for other in keys[i + 1 :]:
            assert geoms[key].intersection(geoms[other]).area < 1e-6, (key, other)
    union = unary_union(list(geoms.values()))
    assert union.area == pytest.approx(expected_area, abs=1e-6)
    assert union.geom_type == "Polygon"  # no gap between the neighbours


_GRID_2X2_420 = (
    {
        "p00": "POLYGON ((0 0, 8.3 0, 8.6 9.5, 0 11.3, 0 0))",
        "p01": "POLYGON ((0 11.3, 8.6 9.5, 9 20, 0 20, 0 11.3))",
        "p10": "POLYGON ((8.3 0, 20 0, 20 11.3, 8.6 9.5, 8.3 0))",
        "p11": "POLYGON ((8.6 9.5, 20 11.3, 20 20, 9 20, 8.6 9.5))",
    },
    {
        "r00": "POLYGON ((0.4 0.6, 12.4 0.6, 9.9 11.1, 0.4 10.8, 0.4 0.6))",
        "r01": "POLYGON ((0.4 10.8, 9.9 11.1, 10.9 20.6, 0.4 20.6, 0.4 10.8))",
        "r10": "POLYGON ((12.4 0.6, 20.4 0.6, 20.4 11.3, 9.9 11.1, 12.4 0.6))",
        "r11": "POLYGON ((9.9 11.1, 20.4 11.3, 20.4 20.6, 10.9 20.6, 9.9 11.1))",
    },
)
_GRID_2X2_421 = (
    {
        "p00": "POLYGON ((0 0, 11 0, 11 11.5, 0 10.2, 0 0))",
        "p01": "POLYGON ((0 10.2, 11 11.5, 9.1 20, 0 20, 0 10.2))",
        "p10": "POLYGON ((11 0, 20 0, 20 11.9, 11 11.5, 11 0))",
        "p11": "POLYGON ((11 11.5, 20 11.9, 20 20, 9.1 20, 11 11.5))",
    },
    {
        "r00": "POLYGON ((0.1 0.4, 11.8 0.4, 9.2 9.9, 0.1 11.4, 0.1 0.4))",
        "r01": "POLYGON ((0.1 11.4, 9.2 9.9, 11 20.4, 0.1 20.4, 0.1 11.4))",
        "r10": "POLYGON ((11.8 0.4, 20.1 0.4, 20.1 10.7, 9.2 9.9, 11.8 0.4))",
        "r11": "POLYGON ((9.2 9.9, 20.1 10.7, 20.1 20.4, 11 20.4, 9.2 9.9))",
    },
)


def test_topology_2x2_grid_has_no_gap_between_neighbours():
    # #420: the nodes of the four features were moved to different positions
    # (a 9 m2 gap, a GeometryCollection and a MultiPolygon).
    thematic, reference = _GRID_2X2_420
    geoms = _align_topology(thematic, reference, 2.0)
    expected = unary_union([from_wkt(wkt) for wkt in thematic.values()]).area
    _assert_gapless_polygons(geoms, expected)


def test_topology_2x2_grid_node_on_reference_line_has_no_overlap():
    # #421: the 4-way node moved onto a reference edge; aligned arcs crossed
    # each other (p00 and p11 overlapped by 64 m2).
    thematic, reference = _GRID_2X2_421
    geoms = _align_topology(thematic, reference, 2.0)
    expected = unary_union([from_wkt(wkt) for wkt in thematic.values()]).area
    _assert_gapless_polygons(geoms, expected)


def test_topology_arcs_meeting_at_a_node_end_at_the_same_point():
    # #420: one position per node, whatever the arcs did.
    thematic, reference = _GRID_2X2_420
    aligner = Aligner(crs="EPSG:31370", processor=TopologyProcessor(ProcessorConfig()))
    aligner.load_thematic_data(
        DictLoader({key: from_wkt(wkt) for key, wkt in thematic.items()})
    )
    aligner.load_reference_data(
        DictLoader({key: from_wkt(wkt) for key, wkt in reference.items()})
    )
    aligner.process(relevant_distances=[2.0])
    processor = aligner.processor
    resolved = next(iter(processor._resolved_cache.values()))
    nodes = resolved["node_positions"]
    aligned = 0
    for arc_id, arc in processor.thematic_geometries_to_process.items():
        line = resolved["arcs"][arc_id]["result"]
        if line is None:  # arc that kept its original geometry
            continue
        aligned += 1
        assert tuple(line.coords[0]) == nodes[tuple(arc.coords[0])]
        assert tuple(line.coords[-1]) == nodes[tuple(arc.coords[-1])]
    assert aligned > 0


def test_resolve_node_prefers_reference_vertex_then_boundary_then_itself():
    aligner = Aligner(crs="EPSG:31370")
    aligner.load_reference_data(DictLoader({"R": Polygon([(0, 0), (10, 0), (10, 10)])}))
    reference = aligner.reference_data
    # vertex within the relevant distance wins over the nearest boundary point
    assert _resolve_node((10.3, 0.4), reference, 1.0) == (10.0, 0.0)
    # no vertex in reach: nearest point on the boundary
    assert _resolve_node((5.0, -0.6), reference, 1.0) == (5.0, 0.0)
    # nothing in reach: the node itself
    assert _resolve_node((50.0, 50.0), reference, 1.0) == (50.0, 50.0)


def test_resolve_crossing_arcs_keeps_original_of_crossing_arc():
    # Two original arcs that do not cross; the aligned version of the second
    # crosses the first: the arc that moved furthest returns to its original.
    originals = {
        0: LineString([(0, 0), (10, 0)]),
        1: LineString([(5, 1), (5, 3)]),
    }
    results = {
        0: {"result": LineString([(0, 0), (10, 0)])},
        1: {"result": LineString([(5, 1), (5, -2)])},
    }
    out = _resolve_crossing_arcs(results, originals, {})
    assert out[0]["result"] is not None
    assert out[1]["result"] is None
    # No crossing: everything stays aligned
    results[1] = {"result": LineString([(5, 1), (5, 2)])}
    out = _resolve_crossing_arcs(results, originals, {})
    assert all(value["result"] is not None for value in out.values())


@pytest.mark.parametrize("relevant_distance", [1.0, 3.0])
def test_topology_jittered_grid_gives_polygons_without_overlap(relevant_distance):
    # A 3x3 grid jittered by up to 2 m (thematic and reference), the setup of
    # the #204 harness.
    import random

    def jittered_grid(rng):
        nodes = {
            (i, j): (i * 10 + rng.uniform(-2, 2), j * 10 + rng.uniform(-2, 2))
            for i in range(4)
            for j in range(4)
        }
        return {
            f"p{i}{j}": Polygon(
                [nodes[i, j], nodes[i + 1, j], nodes[i + 1, j + 1], nodes[i, j + 1]]
            )
            for i in range(3)
            for j in range(3)
        }

    for seed in range(5):
        thematic = jittered_grid(random.Random(seed))
        reference = jittered_grid(random.Random(seed + 1000))
        aligner = Aligner(
            crs="EPSG:31370", processor=TopologyProcessor(ProcessorConfig())
        )
        aligner.load_thematic_data(DictLoader(thematic))
        aligner.load_reference_data(DictLoader(reference))
        results = aligner.process(relevant_distances=[relevant_distance]).results
        geoms = {k: r[relevant_distance]["result"] for k, r in results.items()}
        for key, geom in geoms.items():
            assert geom.geom_type == "Polygon", (seed, key)
            assert geom.is_valid, (seed, key)
        keys = sorted(geoms)
        for i, key in enumerate(keys):
            for other in keys[i + 1 :]:
                assert geoms[key].intersection(geoms[other]).area < 1e-6, (seed, key)
