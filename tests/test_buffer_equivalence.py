"""The faster local/per-part buffers give the same geometry as the full ones."""

import numpy as np
import pytest
import shapely
from shapely import LineString, MultiLineString, MultiPoint, Point, STRtree

from brdr.geometry_utils import _SNAP_BUFFER_MITRE_LIMIT
from brdr.geometry_utils import _buffer_parts_near
from brdr.geometry_utils import buffer_pos
from brdr.processor.base import _buffer_parts


def _random_border(rng, n_rings=40):
    """Noded borders of random (sometimes sharp-angled) polygons."""
    rings = []
    for _ in range(n_rings):
        cx, cy = rng.uniform(0, 200, 2)
        angles = np.sort(rng.uniform(0, 2 * np.pi, rng.integers(3, 9)))
        radii = rng.uniform(2, 15, len(angles))
        coords = np.c_[cx + radii * np.cos(angles), cy + radii * np.sin(angles)]
        rings.append(shapely.Polygon(coords).exterior)
    return shapely.union_all(rings)


@pytest.mark.parametrize("tolerance", [0.5, 1.0, 3.0])
def test_local_border_buffer_matches_full_buffer(tolerance):
    rng = np.random.default_rng(1)
    border = _random_border(rng)
    parts = shapely.get_parts(border)
    tree = STRtree(parts)
    full = buffer_pos(border, tolerance, _SNAP_BUFFER_MITRE_LIMIT)
    for _ in range(200):
        x, y = rng.uniform(0, 200, 2)
        dx, dy = rng.uniform(-20, 20, 2)
        line = LineString([(x, y), (x + dx, y + dy)])
        local = _buffer_parts_near(
            line, parts, tree, tolerance, _SNAP_BUFFER_MITRE_LIMIT * tolerance
        )
        a = shapely.intersection(line, local)
        b = shapely.intersection(line, full)
        assert a.is_empty == b.is_empty
        if not a.is_empty:
            assert a.hausdorff_distance(b) < 1e-5


def test_local_vertex_buffer_matches_full_buffer():
    rng = np.random.default_rng(2)
    points = [Point(xy) for xy in rng.uniform(0, 100, (500, 2))]
    tree = STRtree(points)
    tolerance = 1.5
    full = buffer_pos(MultiPoint(points), tolerance)
    for _ in range(200):
        x, y = rng.uniform(0, 100, 2)
        line = LineString([(x, y), (x + 8, y + 3)])
        local = _buffer_parts_near(line, points, tree, tolerance, tolerance)
        a = shapely.intersection(line, local)
        b = shapely.intersection(line, full)
        assert a.is_empty == b.is_empty
        if not a.is_empty:
            assert a.hausdorff_distance(b) < 1e-5


def test_local_buffer_without_nearby_parts_is_empty():
    parts = [LineString([(0, 0), (1, 0)])]
    line = LineString([(100, 100), (101, 101)])
    assert _buffer_parts_near(line, parts, STRtree(parts), 1, 5).is_empty


@pytest.mark.parametrize("distance", [0.5, 2.0])
def test_buffer_per_part_matches_buffer_of_whole(distance):
    rng = np.random.default_rng(3)
    border = _random_border(rng, n_rings=25)
    segments = MultiLineString(
        [
            LineString(seg)
            for part in shapely.get_parts(border)
            for seg in zip(part.coords[:-1], part.coords[1:])
        ]
    )
    whole = buffer_pos(segments, distance)
    per_part = _buffer_parts(segments, distance)
    assert whole.symmetric_difference(per_part).area < 1e-6 * whole.area
