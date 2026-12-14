"""Regression tests for ``processing_area``: only the part of a feature inside
the area may change, and that part must match what a full run gives there."""

import json
import os

import pytest
import shapely
from shapely import box, from_wkt

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.loader import DictLoader
from brdr.processor import AlignerGeometryProcessor, NetworkGeometryProcessor

CASE = os.path.join(os.path.dirname(__file__), "testdata", "processing_area_case.json")


def _aligner(processor_cls, theme, reference):
    aligner = Aligner(crs="EPSG:31370", processor=processor_cls(ProcessorConfig()))
    aligner.load_thematic_data(DictLoader({"t": theme}))
    aligner.load_reference_data(DictLoader(reference))
    return aligner


def _ideal(full, theme, pa):
    """Full result inside the area, original geometry outside it."""
    return shapely.union(shapely.intersection(full, pa), shapely.difference(theme, pa))


@pytest.fixture(scope="module")
def polygon_case():
    with open(CASE) as f:
        case = json.load(f)
    reference = {k: from_wkt(v) for k, v in case["reference"].items()}
    return (
        from_wkt(case["theme"]),
        from_wkt(case["processing_area"]),
        case["relevant_distance"],
        reference,
    )


def test_polygon_result_inside_area_matches_full_run(polygon_case):
    # Parcels crossing the area boundary used to be judged on their clipped
    # part only, which flipped the decision for the whole parcel (6 m2 off).
    theme, pa, rd, reference = polygon_case
    aligner = _aligner(AlignerGeometryProcessor, theme, reference)
    full = aligner.process(relevant_distances=[rd]).results["t"][rd]["result"]
    scoped = aligner.process(relevant_distances=[rd], processing_area=pa).results["t"][
        rd
    ]["result"]

    assert scoped.is_valid
    assert shapely.symmetric_difference(scoped, _ideal(full, theme, pa)).area < 0.01
    outside = shapely.symmetric_difference(
        shapely.difference(scoped, pa), shapely.difference(theme, pa)
    )
    assert outside.area < 0.01


def _parcel_grid(n=6, size=10.0):
    return {
        f"p{i}_{j}": box(i * size, j * size, (i + 1) * size, (j + 1) * size)
        for i in range(n)
        for j in range(-2, 2)
    }


WOBBLY_LINE = from_wkt(
    "LINESTRING (2 0.8, 8 1.2, 14 0.6, 21 1.3, 27 0.7, 33 1.1, 39 0.9, 45 1.2, 52 0.7)"
)


def _line_parts(geom):
    merged = shapely.line_merge(geom) if geom.geom_type == "MultiLineString" else geom
    return list(getattr(merged, "geoms", [merged]))


def test_line_stays_connected_at_area_boundary():
    reference = _parcel_grid()
    pa = box(0, -5, 25, 5)
    aligner = _aligner(NetworkGeometryProcessor, WOBBLY_LINE, reference)
    full = aligner.process(relevant_distances=[2]).results["t"][2]["result"]
    scoped = aligner.process(relevant_distances=[2], processing_area=pa).results["t"][
        2
    ]["result"]

    assert len(_line_parts(scoped)) == len(_line_parts(full)) == 1
    # Outside the area the original line is kept as it was.
    outside = shapely.difference(scoped, pa)
    expected = shapely.difference(WOBBLY_LINE, pa)
    assert shapely.hausdorff_distance(outside, expected) < 0.01
    # Inside the area the line follows the reference like a full run does.
    inside = shapely.intersection(scoped, shapely.buffer(pa, -2))
    assert (
        shapely.hausdorff_distance(
            inside, shapely.intersection(full, shapely.buffer(pa, -2))
        )
        < 0.01
    )


@pytest.mark.parametrize(
    "processor_cls, theme",
    [
        (AlignerGeometryProcessor, shapely.buffer(WOBBLY_LINE, 4, cap_style="flat")),
        (NetworkGeometryProcessor, WOBBLY_LINE),
    ],
)
def test_predict_with_area_only_changes_inside(processor_cls, theme):
    reference = _parcel_grid()
    pa = box(0, -8, 25, 8)
    aligner = _aligner(processor_cls, theme, reference)
    predictions = aligner.predict(
        relevant_distances=[0.5 * i for i in range(1, 11)], processing_area=pa
    ).results["t"]

    assert predictions
    expected_outside = shapely.difference(theme, pa)
    for pr in predictions.values():
        result = pr["result"]
        assert result.is_valid
        outside = shapely.difference(result, pa)
        assert shapely.hausdorff_distance(outside, expected_outside) < 0.01
        if processor_cls is NetworkGeometryProcessor:
            assert len(_line_parts(result)) == 1


# A rectangle with a narrow spike (about 1 mm wide at its base) out to
# (26.5, 10.6). Cut at the edge of the processing area or work area, the
# spike can collapse to a line in the overlay.
SPIKY_SQUARE = shapely.Polygon(
    [(0, 0), (22, 0), (22, 10), (26.5, 10.6), (22 - 1e-10, 10), (0, 10)]
)


@pytest.mark.parametrize("rd", [0.5, 1.0])
@pytest.mark.parametrize(
    "pa", [box(18, 5, 24, 15), box(22, 5, 30, 15), box(15, -5, 23, 15)]
)
def test_polygon_with_spike_gives_polygon_result(rd, pa):
    # The collapsed spike made the part to process a GeometryCollection
    # (refused: no result) or stayed behind as a loose line.
    reference = {"a": box(0, 0, 10.3, 10.2), "b": box(10.3, 0, 20.3, 10.2)}
    aligner = _aligner(AlignerGeometryProcessor, SPIKY_SQUARE, reference)
    result = aligner.process(relevant_distances=[rd], processing_area=pa).results["t"][
        rd
    ]

    assert result is not None
    assert result["result"].geom_type in ("Polygon", "MultiPolygon")
    assert result["result"].is_valid


@pytest.mark.parametrize(
    "processor_cls", [NetworkGeometryProcessor, AlignerGeometryProcessor]
)
@pytest.mark.parametrize("offset", [0.0, 0.2])
def test_line_along_area_boundary_has_no_gap(processor_cls, offset):
    # The area follows a parcel border and the line runs along that same
    # border (on it or just beside it): neither clearly inside nor outside.
    reference = _parcel_grid()
    line = shapely.LineString(
        [
            (-5, 15 + offset),
            (12, 10 + offset),
            (25, 10 + offset),
            (40, 10 + offset),
            (55, 15),
        ]
    )
    pa = box(10, 0, 30, 10)
    aligner = _aligner(processor_cls, line, reference)
    for rd in (0.5, 1.0):
        result = aligner.process(relevant_distances=[rd], processing_area=pa).results[
            "t"
        ][rd]["result"]
        assert result.geom_type in ("LineString", "MultiLineString")
        assert len(_line_parts(result)) == 1
        assert result.length > 0.9 * line.length


def test_polygon_outside_area_is_kept_whole():
    # The seam cleaning (buffers) may not remove anything outside the area,
    # such as the spike of the input.
    reference = {"a": box(0, 0, 10.3, 10.2), "b": box(10.3, 0, 20.3, 10.2)}
    pa = box(-5, -5, 8, 15)
    aligner = _aligner(AlignerGeometryProcessor, SPIKY_SQUARE, reference)
    result = aligner.process(relevant_distances=[1.0], processing_area=pa).results["t"][
        1.0
    ]["result"]

    original_outside = shapely.difference(SPIKY_SQUARE, pa)
    assert shapely.difference(original_outside, result).is_empty
    assert (
        shapely.difference(shapely.difference(result, pa), original_outside).area < 1e-6
    )


def test_parts_like_drops_collapsed_leftovers():
    # A spike cut at the area edge can collapse into a line (seen on GRB
    # data): for a polygon input only the polygons are kept, for a line
    # input only the lines of non-zero length.
    from brdr.processor.base import BaseProcessor

    square = box(0, 0, 10, 10)
    spike_line = shapely.LineString([(10, 5), (14, 5)])
    collapsed = shapely.GeometryCollection([square, spike_line, shapely.Point(20, 20)])
    assert shapely.equals(BaseProcessor._parts_like(collapsed, square), square)

    line = shapely.LineString([(0, 0), (5, 0)])
    zero_length = shapely.LineString([(7, 7), (7, 7)])
    mixed = shapely.GeometryCollection([line, zero_length, shapely.Point(1, 1)])
    assert shapely.equals(BaseProcessor._parts_like(mixed, line), line)
