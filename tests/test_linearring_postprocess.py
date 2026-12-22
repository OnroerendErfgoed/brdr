"""
Regression tests for #402: a closed line returned as a ``LinearRing`` by the
network processor (e.g. a closed TopoJSON arc) must be post-processed as a
line, not as a polygon.
"""

import pytest
from shapely import LinearRing
from shapely.geometry import LineString
from shapely.geometry import Polygon
from shapely.geometry import box

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.loader import DictLoader
from brdr.processor import NetworkGeometryProcessor
from brdr.processor import TopologyProcessor
from brdr.processor.base import _ring_as_line


def _grid_reference(n=3, size=10.0):
    """A n x n grid of square reference parcels."""
    return {
        f"r{i}_{j}": box(i * size, j * size, (i + 1) * size, (j + 1) * size)
        for i in range(n)
        for j in range(n)
    }


# The center parcel box(10, 10, 20, 20), drawn slightly off (< 1 m), with
# extra vertices on the sides.
_CENTER_RING = [
    (10.6, 9.5),
    (15.0, 9.3),
    (19.4, 10.5),
    (20.6, 15.2),
    (19.6, 20.5),
    (14.8, 20.7),
    (9.4, 19.6),
    (9.6, 14.6),
]

# Outer boundary of the whole grid box(0, 0, 30, 30), drawn slightly off.
_OUTER_RING = [
    (0.5, -0.6),
    (15.2, 0.4),
    (30.6, -0.4),
    (29.5, 15.3),
    (30.4, 30.6),
    (14.6, 29.4),
    (-0.5, 30.5),
    (0.6, 14.8),
]


def _align(processor_cls, geometry, relevant_distance):
    aligner = Aligner(crs="EPSG:31370", processor=processor_cls(ProcessorConfig()))
    aligner.load_thematic_data(DictLoader({"t": geometry}))
    aligner.load_reference_data(DictLoader(_grid_reference()))
    results = aligner.process([relevant_distance]).results
    return results["t"][relevant_distance]["result"]


def test_ring_as_line_converts_only_rings():
    ring = LinearRing(_CENTER_RING)
    line = _ring_as_line(ring)
    assert line.geom_type == "LineString"
    assert line.is_closed
    assert line.equals(LineString(ring.coords))
    polygon = Polygon(_CENTER_RING)
    assert _ring_as_line(polygon) is polygon
    assert _ring_as_line(None) is None


@pytest.mark.parametrize("relevant_distance", [1.0, 2.0, 3.0])
def test_topology_single_polygon_matches_network(relevant_distance):
    # A single feature becomes one closed TopoJSON arc; the network processor
    # returns its aligned path as a LinearRing.
    thematic = Polygon(_CENTER_RING)
    topology = _align(TopologyProcessor, thematic, relevant_distance)
    network = _align(NetworkGeometryProcessor, thematic, relevant_distance)
    expected = box(10, 10, 20, 20)

    assert topology.symmetric_difference(network).area < 0.01
    assert topology.symmetric_difference(expected).area < 0.01


@pytest.mark.parametrize("relevant_distance", [1.0, 2.0])
def test_network_closed_linestring_is_aligned(relevant_distance):
    thematic = LineString(_CENTER_RING + [_CENTER_RING[0]])
    assert thematic.is_closed
    result = _align(NetworkGeometryProcessor, thematic, relevant_distance)

    assert result.geom_type == "LineString"
    assert result.is_closed
    assert result.hausdorff_distance(box(10, 10, 20, 20).exterior) < 0.01


@pytest.mark.parametrize("relevant_distance", [1.0, 2.0])
def test_topology_polygon_with_hole_keeps_hole_aligned(relevant_distance):
    thematic = Polygon(_OUTER_RING, [_CENTER_RING])
    result = _align(TopologyProcessor, thematic, relevant_distance)
    expected = Polygon(
        box(0, 0, 30, 30).exterior.coords, [box(10, 10, 20, 20).exterior.coords]
    )

    assert result.geom_type == "Polygon"
    assert len(result.interiors) == 1
    assert result.symmetric_difference(expected).area < 0.01
