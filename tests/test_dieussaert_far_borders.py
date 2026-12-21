"""Dieussaert keeps the input border where it lies farther than the relevant
distance from every reference border (issue #292): there is nothing to align
to there, so the buffers of the partial decision may not move it."""

import json
import os

import numpy as np
import pytest
import shapely
from shapely import Polygon, box, from_wkt
from shapely.geometry import shape

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig, ProcessorConfig
from brdr.loader import DictLoader
from brdr.processor import DieussaertGeometryProcessor

TESTDATA = os.path.join(os.path.dirname(__file__), "testdata")

# Thematic geometry from issue #292: a part of one GRB ADP parcel, with
# notches far from the parcel borders. The reference fixture is GRB ADP
# around it (downloaded 2026-12-21).
ISSUE_292_WKT = (
    "MULTIPOLYGON (((234786.6136000007390976 190744.86659999936819077, "
    "234787.31449999660253525 190744.61829999834299088, 234789.29689999669790268 "
    "190746.53909999877214432, 234797.30830000340938568 190753.32009999826550484, "
    "234805.48809999972581863 190758.57849999889731407, 234808.40929999947547913 "
    "190764.4213000014424324, 234813.66770000010728836 190772.01669999957084656, "
    "234813.08349999785423279 190777.27510000020265579, 234809.5778999999165535 "
    "190783.11789999902248383, 234809.5778999999165535 190787.20769999921321869, "
    "234812.49930000305175781 190789.54470000043511391, 234821.26330000162124634 "
    "190791.29749999940395355, 234825.9375 190791.29749999940395355, "
    "234833.53289999812841415 190790.12909999862313271, 234843.46549999713897705 "
    "190789.54470000043511391, 234846.38690000027418137 190790.71330000087618828, "
    "234851.0609000027179718 190791.88190000131726265, 234855.73510000109672546 "
    "190791.88190000131726265, 234859.24069999903440475 190790.12909999862313271, "
    "234860.40929999947547913 190784.87070000171661377, 234863.91489999741315842 "
    "190780.78069999814033508, 234870.16189999878406525 190777.59809999912977219, "
    "234871.0471000000834465 190776.77100000157952309, 234873.87269999831914902 "
    "190784.58300000056624413, 234880.08600000292062759 190801.76099999994039536, "
    "234856.96720000356435776 190809.99709999933838844, 234843.66219999641180038 "
    "190814.73690000176429749, 234738.11699999868869781 190852.33700000122189522, "
    "234709.64699999988079071 190772.13599999994039536, 234786.6136000007390976 "
    "190744.86659999936819077)))"
)


def _issue_292_reference():
    with open(os.path.join(TESTDATA, "issue_292_grb_adp.geojson")) as f:
        fc = json.load(f)
    return {
        feat["properties"]["id"]: shape(feat["geometry"]) for feat in fc["features"]
    }


def _process(thematic, reference, distances, reuse=True):
    aligner = Aligner(
        crs="EPSG:31370",
        processor=DieussaertGeometryProcessor(ProcessorConfig()),
        config=AlignerConfig(reuse_equal_results=reuse),
    )
    aligner.load_thematic_data(DictLoader(thematic))
    aligner.load_reference_data(DictLoader(reference))
    return aligner.process(relevant_distances=distances).results


def _far_deviation(original, result, reference, relevant_distance):
    """The change of `original` farther than `relevant_distance` from every
    reference border (inside the references), and the original border there."""
    borders = shapely.union_all([r.boundary for r in reference.values()])
    near = borders.buffer(relevant_distance)
    inside = shapely.union_all(list(reference.values()))
    far_change = original.symmetric_difference(result).intersection(inside) - near
    far_border = original.boundary.intersection(inside) - near
    return far_change, far_border


@pytest.mark.parametrize("relevant_distance", [1.7, 3, 5.4, 6])
def test_issue_292_border_far_from_reference_is_kept(relevant_distance):
    reference = _issue_292_reference()
    original = from_wkt(ISSUE_292_WKT)
    correction_distance = AlignerConfig().correction_distance
    result = _process({"292": original}, reference, [relevant_distance])["292"][
        relevant_distance
    ]["result"]

    far_change, far_border = _far_deviation(
        original, result, reference, relevant_distance
    )
    assert far_border.length > 50  # the notches are far from the parcel borders
    # the result follows the input border there, within the correction distance
    not_followed = far_border.difference(result.boundary.buffer(correction_distance))
    assert not_followed.length < 1e-6
    assert far_change.area < correction_distance


def test_issue_292_reuse_gives_same_results():
    # The input is restored far from the borders, which depends on the
    # distance: reusing equal results may not hide that.
    reference = _issue_292_reference()
    thematic = {"292": from_wkt(ISSUE_292_WKT)}
    distances = [round(0.2 * i, 1) for i in range(31)]
    reused = _process(thematic, reference, distances, reuse=True)["292"]
    each = _process(thematic, reference, distances, reuse=False)["292"]
    for rd in distances:
        assert shapely.equals(reused[rd]["result"], each[rd]["result"]), rd


def _square_parcel():
    return {"parcel": box(0, 0, 60, 60), "south": box(0, -60, 60, 0)}


# Thematic geometries inside a 60 m parcel with features far from its borders:
# a sharp V-shaped notch and a thin spike. Before #292 the partial decision
# filled the notch (rd 6) and removed the spike.
NOTCH = Polygon([(0, 20), (18, 20), (20, 32), (22, 20), (60, 20), (60, 60), (0, 60)])
SPIKE = Polygon([(0, 30), (25, 30), (40, 36), (25, 32), (25, 60), (0, 60)])


@pytest.mark.parametrize(
    "thematic, relevant_distance, tip",
    [(NOTCH, 6, (20, 32)), (SPIKE, 2, (40, 36)), (SPIKE, 4, (40, 36))],
)
def test_features_far_from_reference_borders_are_kept(thematic, relevant_distance, tip):
    reference = _square_parcel()
    result = _process({"t": thematic}, reference, [relevant_distance])["t"][
        relevant_distance
    ]["result"]
    far_change, _ = _far_deviation(thematic, result, reference, relevant_distance)
    assert far_change.area < 0.01
    # the tip of the notch or spike is still there
    assert result.boundary.distance(shapely.Point(tip)) < 0.01


def test_reuse_with_features_far_from_reference_borders():
    reference = _square_parcel()
    thematic = {"notch": NOTCH, "spike": SPIKE}
    distances = [round(0.5 * i, 1) for i in range(15)]
    reused = _process(thematic, reference, distances, reuse=True)
    each = _process(thematic, reference, distances, reuse=False)
    for theme_id in thematic:
        for rd in distances:
            assert shapely.equals(
                reused[theme_id][rd]["result"], each[theme_id][rd]["result"]
            ), (theme_id, rd)


def test_borders_near_reference_still_align():
    # The guard only works far from the borders: near them Dieussaert still
    # aligns (here: thematic borders 0.5 m off the parcel border).
    reference = _square_parcel()
    thematic = box(0.5, 0.5, 60, 60)
    result = _process({"t": thematic}, reference, [2])["t"][2]["result"]
    assert result.symmetric_difference(reference["parcel"]).area < 0.01


def test_overlapping_reference_border_inside_parcel_still_aligns():
    # With overlapping reference layers (e.g. parcels and buildings), the
    # border of another reference inside the parcel is a border to align to.
    reference = {"parcel": box(0, 0, 60, 60), "building": box(20, 20, 30, 30)}
    thematic = box(20.5, 20.5, 30, 30)
    result = _process({"t": thematic}, reference, [2])["t"][2]["result"]
    assert result.symmetric_difference(reference["building"]).area < 0.01


def test_planner_check_is_conservative_on_geos_errors(monkeypatch):
    # A failing overlay in the planner check means "not reusable", never a
    # crash (seen on the Leuven test data).
    def _raise(*args, **kwargs):
        raise shapely.errors.GEOSException("TopologyException")

    monkeypatch.setattr(shapely, "intersection", _raise)
    references = np.array([box(0, 0, 60, 60)])
    changed = np.array([box(20, 20, 21, 40)])
    assert DieussaertGeometryProcessor._changes_far_from_borders(
        references, changed, changed, np.array([0]), 2, 0.01
    )
