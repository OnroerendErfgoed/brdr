"""Remarks of the Anchor processor (#473)."""

from shapely.geometry import LineString

import brdr.processor.anchor as anchor_module
from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import ProcessRemark
from brdr.graph_backend import NoPath
from brdr.loader import DictLoader
from brdr.processor import AnchorGeometryProcessor
from brdr.processor.anchor import DirectedAnchorGeometryProcessor

X0, Y0 = 100000.0, 200000.0

# Reference with a vertex every 25 m: every anchor of the line can be matched.
DENSE = {
    "way": LineString([(X0 + 25 * i, Y0) for i in range(13)]),
}
# Reference with vertices only at the junctions: only the ends can be matched.
SPARSE = {
    "way-1": LineString([(X0, Y0), (X0 + 150, Y0)]),
    "way-2": LineString([(X0 + 150, Y0), (X0 + 300, Y0)]),
}
# 2-4 m off the reference, with a vertex every 50-80 m (periodic anchors at
# 100 and 200 m).
LINE = LineString(
    [
        (X0 + 1, Y0 + 2),
        (X0 + 70, Y0 + 2.5),
        (X0 + 140, Y0 + 3.5),
        (X0 + 220, Y0 + 2),
        (X0 + 299, Y0 + 2),
    ]
)


def _remarks(processor, reference, rd=6.0, line=LINE):
    aligner = Aligner(crs="EPSG:31370", processor=processor)
    aligner.load_thematic_data(DictLoader({"t": line}))
    aligner.load_reference_data(DictLoader(reference))
    res = aligner.process(relevant_distances=[rd]).results["t"][rd]
    return res["result"], res["properties"][REMARK_FIELD_NAME]


def test_unmatched_anchor_gives_remark():
    """Regression #473: unmatched anchors keep their original point."""
    result, remarks = _remarks(AnchorGeometryProcessor(ProcessorConfig()), SPARSE)
    assert ProcessRemark.ANCHOR_UNMATCHED_ORIGINAL_KEPT in remarks
    # the original point of the periodic anchor at 100 m is still in the result
    assert result.distance(LINE.interpolate(99)) < 3.0
    assert max(abs(y - Y0) for _, y in result.coords) > 1.0


def test_all_anchors_matched_has_no_remark():
    result, remarks = _remarks(AnchorGeometryProcessor(ProcessorConfig()), DENSE)
    assert ProcessRemark.ANCHOR_UNMATCHED_ORIGINAL_KEPT not in remarks
    # fully aligned: on the reference
    assert max(abs(y - Y0) for _, y in result.coords) < 0.01


def _no_route(monkeypatch):
    monkeypatch.setattr(
        anchor_module, "find_best_path_in_network", lambda *a, **k: None
    )

    def _raise(*args, **kwargs):
        raise NoPath("no path")

    monkeypatch.setattr(anchor_module, "shortest_path", _raise)


def test_directed_without_path_returns_line_with_remark(monkeypatch):
    """Regression #473: no directed path: the line is returned unchanged."""
    _no_route(monkeypatch)
    result, remarks = _remarks(
        DirectedAnchorGeometryProcessor(ProcessorConfig()), DENSE
    )
    assert ProcessRemark.NO_DIRECTED_PATH_ORIGINAL_RETURNED in remarks
    assert result.equals(LINE)


def test_undirected_without_path_has_no_directed_remark(monkeypatch):
    """Undirected: a straight connection is made, no 'no path' remark."""
    _no_route(monkeypatch)
    _, remarks = _remarks(AnchorGeometryProcessor(ProcessorConfig()), DENSE)
    assert ProcessRemark.NO_DIRECTED_PATH_ORIGINAL_RETURNED not in remarks


def test_directed_with_path_has_no_remark():
    result, remarks = _remarks(
        DirectedAnchorGeometryProcessor(ProcessorConfig()), DENSE
    )
    assert ProcessRemark.NO_DIRECTED_PATH_ORIGINAL_RETURNED not in remarks
    assert max(abs(y - Y0) for _, y in result.coords) < 0.01
