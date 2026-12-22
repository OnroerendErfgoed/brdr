"""AnchorGeometryProcessor matches its anchors to reference vertices (#441).

Documented behaviour (docs/processor-selection.qmd): an anchor is matched to a
*vertex* of the reference network. On a centreline that only has vertices at
its junctions, a thematic line that lies a few metres next to it has no vertex
within reach for its anchors, so it stays (almost) unaligned. Network routes
over the reference lines themselves and aligns it. These tests pin that
difference: if the Anchor processor ever starts matching anchors to the
reference line, update the documentation together with these tests.
"""

import pytest
from shapely.geometry import LineString

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.loader import DictLoader
from brdr.processor import AnchorGeometryProcessor, NetworkGeometryProcessor

CRS = "EPSG:31370"
X0, Y0 = 100000.0, 200000.0

# Street centrelines with vertices only at the junctions (x = 0, 150, 300).
STREETS = {
    "way-1": LineString([(X0, Y0), (X0 + 150, Y0)]),
    "way-2": LineString([(X0 + 150, Y0), (X0 + 300, Y0)]),
}
CENTRELINE = LineString([(X0, Y0), (X0 + 300, Y0)])

# A main 2-4 m off the centreline, with a vertex every 50-80 m.
MAIN = LineString(
    [
        (X0 + 5, Y0 + 3),
        (X0 + 70, Y0 + 2.5),
        (X0 + 140, Y0 + 3.5),
        (X0 + 220, Y0 + 2),
        (X0 + 295, Y0 + 4),
    ]
)


def _align(processor_class, relevant_distance, reference=STREETS):
    aligner = Aligner(crs=CRS, processor=processor_class(config=ProcessorConfig()))
    aligner.load_thematic_data(DictLoader({"main": MAIN}))
    aligner.load_reference_data(DictLoader(reference))
    result = aligner.process(relevant_distances=[relevant_distance])
    return result.results["main"][relevant_distance]["result"]


@pytest.mark.parametrize("relevant_distance", [5.0, 6.0])
def test_network_aligns_line_on_vertex_poor_centreline(relevant_distance):
    result = _align(NetworkGeometryProcessor, relevant_distance)
    assert result.is_valid and not result.is_empty
    # the main now follows the centreline
    assert max(abs(y - Y0) for _, y in result.coords) < 0.5


@pytest.mark.parametrize("relevant_distance", [5.0, 6.0])
def test_anchor_leaves_line_off_vertex_poor_centreline(relevant_distance):
    """Only the line ends, next to the junction vertices, can be matched."""
    network = _align(NetworkGeometryProcessor, relevant_distance)
    anchor = _align(AnchorGeometryProcessor, relevant_distance)
    deviation_anchor = max(abs(y - Y0) for _, y in anchor.coords)
    deviation_network = max(abs(y - Y0) for _, y in network.coords)
    # Anchor keeps (most of) the 2-4 m offset, Network removes it.
    assert deviation_anchor >= 2.0
    assert deviation_network < 0.5
    assert anchor.hausdorff_distance(CENTRELINE) > network.hausdorff_distance(
        CENTRELINE
    )


def test_anchor_aligns_when_reference_has_vertices_near_the_anchors():
    """Same street with a vertex every 5 m: the anchors find vertices and the line aligns."""
    dense = {
        f"way-{i}": LineString([(X0 + 5 * i, Y0), (X0 + 5 * (i + 1), Y0)])
        for i in range(60)
    }
    anchor = _align(AnchorGeometryProcessor, 5.0, reference=dense)
    assert max(abs(y - Y0) for _, y in anchor.coords) < 0.5
