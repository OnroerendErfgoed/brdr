"""Tests for the pure functions in brdr.reference_comparison (#498)."""

from shapely import from_wkt

from brdr.aligner import Aligner
from brdr.enums import DiffMetric
from brdr.loader import DictLoader
from brdr.reference_comparison import compare_to_reference
from brdr.reference_comparison import get_difference_metrics_for_thematic_data


def _aligner():
    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(
        DictLoader({"t1": from_wkt("POLYGON ((0 0,0 10,10 10,10 0,0 0))")})
    )
    aligner.load_reference_data(
        DictLoader(
            {
                "r1": from_wkt("POLYGON ((0 0,0 10,6 10,6 0,0 0))"),
                "r2": from_wkt("POLYGON ((6 0,6 10,20 10,20 0,6 0))"),
            }
        )
    )
    return aligner


def _stable(observation):
    return {k: v for k, v in observation.items() if k != "alignment_date"}


def test_function_matches_aligner_delegate():
    """The Aligner delegate returns what the pure function returns."""
    aligner = _aligner()
    geom = from_wkt("POLYGON ((1 1,1 9,9 9,9 1,1 1))")
    direct = compare_to_reference(
        geom,
        reference_data=aligner.reference_data,
        correction_distance=aligner.correction_distance,
        mitre_limit=aligner.mitre_limit,
        with_geom=True,
    )
    assert _stable(direct) == _stable(aligner.compare_to_reference(geom, True))
    assert set(direct["reference_features"]) == {"r1", "r2"}
    assert direct["reference_od"] is None


def test_od_area_uses_reference_data_and_correction_distance():
    aligner = _aligner()
    geom = from_wkt("POLYGON ((15 0,15 10,30 10,30 0,15 0))")  # 5 wide outside r2
    observation = compare_to_reference(geom, aligner.reference_data, 0.0, 5.0)
    assert observation["full"] is False
    assert observation["reference_features"]["r2"]["full"] is False
    assert abs(observation["reference_od"]["area"] - 100.0) < 1e-6
    # A correction distance larger than the OD width removes it as a sliver.
    filtered = compare_to_reference(geom, aligner.reference_data, 6.0, 5.0)
    assert filtered["reference_od"] is None


def test_difference_metrics_function_matches_delegate():
    aligner = _aligner()
    results = aligner.process([0.5, 1.0]).results
    direct = get_difference_metrics_for_thematic_data(
        results,
        thematic_data=aligner.thematic_data,
        reference_data=aligner.reference_data,
        diff_metric=DiffMetric.REFERENCE_USAGE,
        line_stability_tolerance=aligner.line_stability_tolerance,
    )
    delegate = aligner.get_difference_metrics_for_thematic_data(
        results, diff_metric=DiffMetric.REFERENCE_USAGE
    )
    assert direct == delegate
    assert set(direct["t1"]) == {0.5, 1.0}
