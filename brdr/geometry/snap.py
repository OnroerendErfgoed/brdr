"""Snapping of geometries to reference vertices (`snap_geometry_to_reference` and helpers)."""

from typing import List, Tuple

import numpy as np
from math import sqrt
import shapely
from shapely import get_coordinates
from shapely import STRtree
from shapely import remove_repeated_points
from shapely import get_parts
from shapely import make_valid
from shapely.geometry import (
    Point,
    LineString,
    Polygon,
    MultiPoint,
    MultiLineString,
    MultiPolygon,
    GeometryCollection,
)
from shapely.geometry.base import BaseGeometry
from shapely.lib import line_merge
from shapely.ops import nearest_points
from shapely.ops import substring

from brdr.constants import DEFAULT_ANGLE_THRESHOLD_DEGREES
from brdr.logger import get_logger
from brdr.enums import SnapStrategy
from brdr.geometry.operations import (
    buffer_neg_pos,
    buffer_pos,
    safe_intersection,
    safe_unary_union,
)
from brdr.geometry.shapes import closest_line
from brdr.geometry.convert import to_multi

log = get_logger(__name__)


def snap_geometry_to_reference(
    geometry,
    reference,
    snap_strategy=SnapStrategy.NO_PREFERENCE,
    max_segment_length=-1,
    tolerance=1,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
    correction_distance=0.01,
):
    """
    Snap a geometry to a reference. Interior rings of polygons are snapped like
    the exterior. `correction_distance` is the clean-up tolerance: polygon
    results are cleaned with `buffer_neg_pos`, and repeated vertices of line
    results within this distance are removed.
    """
    if geometry is None or geometry.is_empty or reference is None or reference.is_empty:
        return geometry
    geometry = to_multi(geometry, geomtype=None)
    if geometry.geom_type == "MultiPoint":
        result = _snap_point_to_reference(
            geometry,
            reference=reference,
            snap_strategy=snap_strategy,
            tolerance=tolerance,
            angle_threshold_degrees=angle_threshold_degrees,
        )
    elif geometry.geom_type == "MultiLineString":
        if max_segment_length > 0:
            geometry = _refine_multiline_near_reference_vertices(
                geometry,
                reference=reference,
                tolerance=tolerance,
                max_segment_length=max_segment_length,
            )
        result = _snap_line_to_reference(
            geometry,
            reference=reference,
            snap_strategy=snap_strategy,
            tolerance=tolerance,
            correction_distance=correction_distance,
            angle_threshold_degrees=angle_threshold_degrees,
        )
    elif geometry.geom_type == "MultiPolygon":
        if max_segment_length > 0:
            geometry = _refine_multipolygon_near_reference_vertices(
                geometry,
                reference=reference,
                tolerance=tolerance,
                max_segment_length=max_segment_length,
            )
        result = _snap_polygon_to_reference(
            geometry,
            reference=reference,
            snap_strategy=snap_strategy,
            tolerance=tolerance,
            correction_distance=correction_distance,
            angle_threshold_degrees=angle_threshold_degrees,
        )

    elif geometry.geom_type == "GeometryCollection":
        results = []
        for geom in geometry.geoms:
            result = snap_geometry_to_reference(
                geom,
                reference=reference,
                snap_strategy=snap_strategy,
                max_segment_length=max_segment_length,
                tolerance=tolerance,
                angle_threshold_degrees=angle_threshold_degrees,
                correction_distance=correction_distance,
            )
            results.append(result)
        result = safe_unary_union(results)

    else:
        raise NotImplementedError(
            f"snapping for this type of geometry is not implemented: {str(geometry.geom_type)}"
        )
    return result


def _refine_multiline_near_reference_vertices(
    multiline: MultiLineString,
    reference: BaseGeometry,
    tolerance: float,
    max_segment_length: float,
) -> MultiLineString:
    if multiline is None or multiline.is_empty:
        return multiline
    ref_coords = list(get_coordinates(reference))
    if len(ref_coords) == 0:
        return multiline

    ref_vertex_points = list(shapely.points(np.asarray(ref_coords, dtype=float)))
    ref_vertex_tree = STRtree(ref_vertex_points) if ref_vertex_points else None

    refined_lines = []
    for line in multiline.geoms:
        refined_lines.append(
            _refine_line_near_reference_vertices(
                line,
                ref_vertex_points=ref_vertex_points,
                ref_vertex_tree=ref_vertex_tree,
                tolerance=tolerance,
                max_segment_length=max_segment_length,
            )
        )
    return MultiLineString(refined_lines)


def _refine_multipolygon_near_reference_vertices(
    multipolygon: MultiPolygon,
    reference: BaseGeometry,
    tolerance: float,
    max_segment_length: float,
) -> MultiPolygon:
    if multipolygon is None or multipolygon.is_empty:
        return multipolygon
    ref_coords = list(get_coordinates(reference))
    if len(ref_coords) == 0:
        return multipolygon

    ref_vertex_points = list(shapely.points(np.asarray(ref_coords, dtype=float)))
    ref_vertex_tree = STRtree(ref_vertex_points) if ref_vertex_points else None

    refined_polygons = []
    for polygon in multipolygon.geoms:
        # exterior
        exterior_line = LineString(polygon.exterior.coords)
        exterior_refined = _refine_line_near_reference_vertices(
            exterior_line,
            ref_vertex_points=ref_vertex_points,
            ref_vertex_tree=ref_vertex_tree,
            tolerance=tolerance,
            max_segment_length=max_segment_length,
        )
        exterior_coords = list(exterior_refined.coords)
        if exterior_coords[0] != exterior_coords[-1]:
            exterior_coords.append(exterior_coords[0])

        # interiors
        interior_rings = []
        for interior in polygon.interiors:
            interior_line = LineString(interior.coords)
            interior_refined = _refine_line_near_reference_vertices(
                interior_line,
                ref_vertex_points=ref_vertex_points,
                ref_vertex_tree=ref_vertex_tree,
                tolerance=tolerance,
                max_segment_length=max_segment_length,
            )
            interior_coords = list(interior_refined.coords)
            if interior_coords[0] != interior_coords[-1]:
                interior_coords.append(interior_coords[0])
            interior_rings.append(interior_coords)

        refined_polygon = make_valid(Polygon(exterior_coords, interior_rings))
        if refined_polygon is None or refined_polygon.is_empty:
            refined_polygon = polygon
        refined_polygons.append(refined_polygon)
    return to_multi(safe_unary_union(refined_polygons), geomtype="Polygon")


def _refine_line_near_reference_vertices(
    line: LineString,
    ref_vertex_points: List[Point],
    ref_vertex_tree: STRtree,
    tolerance: float,
    max_segment_length: float,
) -> LineString:
    if line is None or line.is_empty or line.length == 0:
        return line

    nearby_ref_points = []
    if ref_vertex_tree is not None:
        try:
            hits = ref_vertex_tree.query(line, predicate="dwithin", distance=tolerance)
            for h in hits:
                if isinstance(h, (int, np.integer)):
                    nearby_ref_points.append(ref_vertex_points[int(h)])
                else:
                    nearby_ref_points.append(h)
        except Exception:
            nearby_ref_points = [
                p for p in ref_vertex_points if line.distance(p) <= tolerance
            ]
    if not nearby_ref_points:
        return line

    # Keep original vertices and only add local refinement around projected ref
    # vertices. Projections and interpolations in bulk (the same GEOS calls
    # as line.project / line.interpolate).
    line_length = line.length
    sample_distances = [0.0, line_length]
    inner = get_coordinates(line)[1:-1]
    if len(inner):
        sample_distances.extend(
            shapely.line_locate_point(line, shapely.points(inner)).tolist()
        )

    half_step = max_segment_length / 2.0
    for d in shapely.line_locate_point(line, nearby_ref_points).tolist():
        sample_distances.extend(
            [
                max(0.0, d - half_step),
                d,
                min(line_length, d + half_step),
            ]
        )

    sample_distances = sorted(set(round(float(d), 9) for d in sample_distances))
    interpolated = get_coordinates(
        shapely.line_interpolate_point(line, sample_distances)
    ).tolist()
    new_coords = []
    for x, y in interpolated:
        coord = (x, y)
        if not new_coords or coord != new_coords[-1]:
            new_coords.append(coord)

    if len(new_coords) < 2:
        return line
    return LineString(new_coords)


def _snap_point_to_reference(
    geometry,
    reference,
    snap_strategy=SnapStrategy.NO_PREFERENCE,
    tolerance=1,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
):
    if geometry is None or geometry.is_empty or reference is None or reference.is_empty:
        return geometry

    if geometry.geom_type == "Point":
        geometry = MultiPoint([geometry])

    ref_border, ref_borders, ref_coords = _get_ref_objects(reference)
    ref_vertices_objs = (
        list(shapely.points(np.asarray(ref_coords, dtype=float)))
        if len(ref_coords)
        else []
    )
    tree = STRtree(ref_vertices_objs) if ref_vertices_objs else None
    end_vertices, angle_vertices = _get_reference_vertex_priority_sets(
        ref_borders, angle_threshold_degrees=angle_threshold_degrees
    )

    if len(ref_coords) == 0:
        snap_strategy = SnapStrategy.NO_PREFERENCE

    points = []
    for geom in geometry.geoms:
        coords = list(geom.coords)
        coordinates = []
        for idx, _coord in enumerate(coords):
            p = Point(coords[idx])
            p_snapped, bool_snapped, ref_vertices = _get_snapped_point(
                p,
                ref_border,
                tree,
                ref_vertices_objs,
                snap_strategy,
                tolerance,
                end_vertices=end_vertices,
                angle_vertices=angle_vertices,
            )
            coordinates.append(p_snapped.coords[0])

        # convert coordinates back to a point
        point = make_valid(Point(coordinates))
        points.append(point)
    result = safe_unary_union(points)
    return result


def _snap_line_to_reference(
    geometry,
    reference,
    snap_strategy=SnapStrategy.NO_PREFERENCE,
    tolerance=1,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
    correction_distance=0.01,
):
    from brdr.graph_utils import longest_linestring_from_multilinestring

    # return snap(geometry,reference,tolerance)
    if geometry is None or geometry.is_empty or reference is None or reference.is_empty:
        return geometry

    if geometry.geom_type == "LineString":
        geometry = MultiLineString([geometry])

    ref_border, ref_borders, ref_coords = _get_ref_objects(reference)
    if len(ref_coords) == 0:
        snap_strategy = SnapStrategy.NO_PREFERENCE

    lines = []
    for geom in geometry.geoms:
        coords = list(geom.coords)
        coordinates = _get_snapped_coordinates(
            coords,
            ref_border,
            ref_borders,
            ref_coords,
            snap_strategy,
            tolerance,
            angle_threshold_degrees=angle_threshold_degrees,
        )

        # convert coordinates back to a line
        linestring = make_valid(LineString(coordinates))
        lines.append(linestring)
    result = safe_unary_union(lines)

    result = longest_linestring_from_multilinestring(
        result
    )  # Solves overshoots in multilinestrings to return a linestring
    # Snapping several vertices onto one reference vertex leaves repeated
    # (numerically equal) vertices; remove them as the polygon path does.
    return remove_repeated_points(result, correction_distance)


def _snap_polygon_to_reference(
    geometry,
    reference,
    snap_strategy=SnapStrategy.PREFER_VERTICES,
    tolerance=1,
    correction_distance=0.01,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
):
    if geometry is None or geometry.is_empty or reference is None or reference.is_empty:
        return geometry
    geometry = to_multi(geometry, geomtype="Polygon")

    ref_border, ref_borders, ref_coords = _get_ref_objects(reference)
    if len(ref_coords) == 0:
        snap_strategy = SnapStrategy.NO_PREFERENCE
    polygons = []
    for geom in geometry.geoms:
        rings = []
        for ring in [geom.exterior, *geom.interiors]:
            rings.append(
                _get_snapped_coordinates(
                    list(ring.coords),
                    ref_border,
                    ref_borders,
                    ref_coords,
                    snap_strategy,
                    tolerance,
                    angle_threshold_degrees=angle_threshold_degrees,
                )
            )
        # convert coordinates back to a polygon; a snapped hole that collapses
        # or leaves the exterior is dropped by make_valid
        polygon = make_valid(Polygon(rings[0], rings[1:]))
        polygons.append(polygon)
    return buffer_neg_pos(safe_unary_union(polygons), correction_distance)


def _get_ref_objects(reference):
    # reference = safe_intersection(
    #     reference, buffer_pos(geometry, tolerance * BUFFER_MULTIPLICATION_FACTOR)
    # )
    ref_coords = list(get_coordinates(reference))
    reference_list = []
    if reference.geom_type == "GeometryCollection":
        for r in reference.geoms:
            reference_list.append(to_multi(r, geomtype=None))
    else:
        reference_list.append(to_multi(reference, geomtype=None))
    ref_borders = []
    for r in reference_list:
        for g in r.geoms:
            if g.geom_type == "Polygon":
                ref_borders.append(g.exterior)
                ref_borders.extend([interior for interior in g.interiors])
            elif g.geom_type == "LineString":
                ref_borders.append(g)
            elif g.geom_type == "Point":
                ref_borders.append(g)  # point
    ref_border = safe_unary_union(ref_borders)
    return ref_border, ref_borders, ref_coords


# mitre_limit of buffer_pos as used for the snap buffers
_SNAP_BUFFER_MITRE_LIMIT = 5


# Extra tolerance (m) for snapping a point constructed on the edge of the
# tolerance zone, so that it always snaps (0.01 mm).
_SNAP_EDGE_MARGIN = 1e-5


def _buffer_parts_near(line, parts, tree, tolerance, reach):
    """
    Buffer (as `buffer_pos`) the parts of a reference that lie within `reach`
    of `line`.

    The buffer of a collection is the union of the buffers of its parts, and
    the buffer of a part can only reach `line` when the part lies within
    `reach` of it (the buffer distance, or the mitre-limit distance for
    lines). Intersected with `line`, the result therefore equals that of
    buffering the complete reference, at a cost that depends only on the
    parts near the line.
    """
    if tree is None or len(parts) == 0:
        return Polygon()
    # small margin against floating-point noise in the distance test
    idx = tree.query(line, predicate="dwithin", distance=reach * 1.01 + 1e-9)
    if len(idx) == 0:
        return Polygon()
    near = [parts[int(i)] for i in np.sort(idx)]
    if all(g.geom_type == "Point" for g in near):
        geom = MultiPoint(near)
    elif all(g.geom_type == "LineString" for g in near):
        geom = MultiLineString(near)
    else:
        geom = GeometryCollection(near)
    return buffer_pos(geom, tolerance, _SNAP_BUFFER_MITRE_LIMIT)


def _get_snapped_coordinates(
    coords: List[Tuple[float, float]],
    ref_border: LineString,
    ref_borders: List[LineString],
    ref_coords: List[Tuple[float, float]],
    snap_strategy: str,
    tolerance: float,
    angle_threshold_degrees: float = DEFAULT_ANGLE_THRESHOLD_DEGREES,
) -> List[Tuple[float, float]]:
    """
    Snaps a sequence of coordinates to reference geometries using optimized spatial lookups.

    This function iterates through vertices of a polyline and snaps them to a
    reference border or specific vertices. It optimizes performance by using an
    STRtree for nearest-neighbor lookups and pre-calculating buffers to avoid
    redundant geometric operations within the loop.

    Parameters
    ----------
    coords : list of tuple of float
        The input coordinates (vertices) to be snapped.
    ref_border : LineString
        The primary reference line used for snapping.
    ref_borders : list of LineString
        A collection of reference borders used for sub-linestring interpolation.
    ref_coords : list of tuple of float
        A list of (x, y) coordinates representing reference vertices.
    snap_strategy : str
        The snapping strategy to employ (e.g., 'PREFER_VERTICES').
    tolerance : float
        The maximum distance allowed for a coordinate to be snapped.

    Returns
    -------
    list of tuple of float
        A list of snapped coordinates, including interpolated vertices where
        snapping to a reference path was successful.
    """
    if not coords:
        return []

    coordinates = []

    # 1. Lazy spatial index on the parts of the reference border, for the
    # mixed case (only built when needed)
    border_parts = None
    border_parts_tree = None

    # Initialize Spatial Index (STRtree) for log(N) vertex lookups
    ref_vertices_objs = (
        list(shapely.points(np.asarray(ref_coords, dtype=float)))
        if len(ref_coords)
        else []
    )
    tree = STRtree(ref_vertices_objs) if ref_vertices_objs else None
    nearest_on_border = _NearestOnLines(ref_border) if not ref_border.is_empty else None
    if nearest_on_border is not None:
        nearest_on_border.prime(coords)
    end_vertices, angle_vertices = _get_reference_vertex_priority_sets(
        ref_borders, angle_threshold_degrees=angle_threshold_degrees
    )
    # Spatial index for nearest reference border lookup
    ref_lines_tree = STRtree(ref_borders) if ref_borders else None

    # 2. Cache the snapped start point for the first iteration
    p_start = Point(coords[0])
    p_start_snapped, bool_start_snapped, ref_vertices_start = _get_snapped_point(
        p_start,
        ref_border,
        tree,
        ref_vertices_objs,
        snap_strategy,
        tolerance,
        end_vertices=end_vertices,
        angle_vertices=angle_vertices,
        nearest_on_line=nearest_on_border,
    )

    for idx in range(1, len(coords)):
        p_end = Point(coords[idx])

        # Only snap the end point (the start point is carried over from the previous iteration)
        p_end_snapped, bool_end_snapped, ref_vertices_end = _get_snapped_point(
            p_end,
            ref_border,
            tree,
            ref_vertices_objs,
            snap_strategy,
            tolerance,
            end_vertices=end_vertices,
            angle_vertices=angle_vertices,
            nearest_on_line=nearest_on_border,
        )

        coordinates.append(p_start_snapped.coords[0])

        if not bool_start_snapped and not bool_end_snapped:
            # No snapping required for either point, proceed normally
            coordinates.append(p_end_snapped.coords[0])

        elif bool_start_snapped and bool_end_snapped:
            # Both points snapped: retrieve the path along the reference borders
            coordinates.extend(
                _get_sublinestring_coordinates(
                    p_end,
                    p_end_snapped,
                    p_start,
                    p_start_snapped,
                    ref_borders,
                    ref_lines_tree,
                    tolerance,
                )
            )
            coordinates.append(p_end_snapped.coords[0])

        else:
            # Mixed scenario: one point is snapped, the other is not
            line = LineString([p_start, p_end])

            # Buffer only the reference parts near this segment: identical
            # to buffering the whole reference where it meets the segment,
            # but independent of the size of the reference.
            if ref_vertices_start or ref_vertices_end:
                curr_ref_buffered = _buffer_parts_near(
                    line, ref_vertices_objs, tree, tolerance, tolerance
                )
            else:
                if border_parts is None:
                    border_parts = get_parts(ref_border)
                    border_parts_tree = STRtree(border_parts)
                curr_ref_buffered = _buffer_parts_near(
                    line,
                    border_parts,
                    border_parts_tree,
                    tolerance,
                    # a mitre join reaches up to mitre_limit x the distance
                    _SNAP_BUFFER_MITRE_LIMIT * tolerance,
                )
            intersected_line = safe_intersection(line, curr_ref_buffered)

            if (
                not intersected_line.is_empty
                and intersected_line.geom_type == "LineString"
            ):
                boundary = intersected_line.boundary.geoms
                first, last = boundary[0], boundary[-1]

                # Efficiently determine the midpoint for snapping
                p_mid = last if first == p_start else first if last == p_end else None

                if p_mid:
                    # p_mid lies on the edge of the tolerance zone, at
                    # exactly `tolerance` from the reference: without a
                    # margin, floating-point noise decides whether it snaps.
                    p_mid_snapped, _, _ = _get_snapped_point(
                        p_mid,
                        ref_border,
                        tree,
                        ref_vertices_objs,
                        snap_strategy,
                        tolerance + _SNAP_EDGE_MARGIN,
                        end_vertices=end_vertices,
                        angle_vertices=angle_vertices,
                        nearest_on_line=nearest_on_border,
                    )

                    if first == p_start:
                        coordinates.extend(
                            _get_sublinestring_coordinates(
                                p_mid,
                                p_mid_snapped,
                                p_start,
                                p_start_snapped,
                                ref_borders,
                                ref_lines_tree,
                                tolerance,
                            )
                        )
                        coordinates.append(p_mid_snapped.coords[0])
                    else:
                        coordinates.append(p_mid_snapped.coords[0])
                        coordinates.extend(
                            _get_sublinestring_coordinates(
                                p_end,
                                p_end_snapped,
                                p_mid,
                                p_mid_snapped,
                                ref_borders,
                                ref_lines_tree,
                                tolerance,
                            )
                        )

            coordinates.append(p_end_snapped.coords[0])

        # 3. Prepare for next iteration: current 'end' becomes next 'start'
        p_start = p_end
        p_start_snapped = p_end_snapped
        bool_start_snapped = bool_end_snapped
        ref_vertices_start = ref_vertices_end

    return coordinates


def _point_distance(x0, y0, x1, y1):
    """Distance between two points, computed like GEOS does for two Points
    (sqrt(dx * dx + dy * dy)), without creating shapely objects."""
    dx = x0 - x1
    dy = y0 - y1
    return sqrt(dx * dx + dy * dy)


class _NearestOnLines:
    """
    ``nearest_points(geometry, point)[0]`` for a large MultiLineString, via a
    spatial index on its parts.

    GEOS goes through the parts in order and keeps the first part with the
    smallest distance; the nearest point on that part is the same as on the
    whole geometry. With an index only the nearest parts are measured: the
    first one (lowest index) of the parts at the smallest distance is used.
    """

    def __init__(self, geometry: BaseGeometry):
        self.geometry = geometry
        self.parts = None
        self.tree = None
        if geometry.geom_type == "MultiLineString":
            parts = get_parts(geometry)
            if len(parts) > 1:
                self.parts = parts
                self.tree = STRtree(parts)

        self._known = {}

    def prime(self, coords) -> None:
        """Compute the nearest point for all ``coords`` at once (the same
        GEOS shortest-line calculation as ``point``, in bulk)."""
        xy = np.asarray(coords, dtype=float).reshape(-1, 2)
        if len(xy) == 0:
            return
        points = shapely.points(xy)
        if self.tree is None:
            targets = np.full(len(points), self.geometry, dtype=object)
        else:
            input_idx, tree_idx = self.tree.query_nearest(points, all_matches=True)
            if len(input_idx) == 0:
                return
            first = np.full(len(points), -1, dtype=np.int64)
            # lowest part index per input point (as in ``point``)
            order = np.lexsort((tree_idx, input_idx))
            input_sorted, tree_sorted = input_idx[order], tree_idx[order]
            starts = np.r_[0, np.flatnonzero(np.diff(input_sorted)) + 1]
            first[input_sorted[starts]] = tree_sorted[starts]
            found = first >= 0
            points, xy = points[found], xy[found]
            targets = self.parts[first[found]]
        nearest = shapely.get_point(shapely.shortest_line(targets, points), 0)
        for (x, y), p in zip(xy.tolist(), nearest):
            self._known[(x, y)] = p

    def point(self, point: Point) -> Point:
        known = self._known.get((point.x, point.y))
        if known is not None:
            return known
        if self.tree is None:
            return nearest_points(self.geometry, point)[0]
        hits = self.tree.query_nearest(point, all_matches=True)
        if len(hits) == 0:
            return nearest_points(self.geometry, point)[0]
        return nearest_points(self.parts[int(np.min(hits))], point)[0]


def _as_coord_tuple(point: Point) -> Tuple[float, float]:
    return (float(point.x), float(point.y))


def _angle_between_vectors_degrees(vec_a: np.ndarray, vec_b: np.ndarray) -> float:
    """
    Compute the unsigned angle in degrees between two vectors.
    Returns 180.0 for degenerate vectors.
    """
    norm_a = float(np.linalg.norm(vec_a))
    norm_b = float(np.linalg.norm(vec_b))
    if norm_a == 0.0 or norm_b == 0.0:
        return 180.0
    cos_theta = float(np.dot(vec_a, vec_b) / (norm_a * norm_b))
    cos_theta = float(np.clip(cos_theta, -1.0, 1.0))
    return float(np.degrees(np.arccos(cos_theta)))


def _vertex_angle_degrees(a, b, c) -> float:
    ab = np.array([a[0] - b[0], a[1] - b[1]], dtype=float)
    cb = np.array([c[0] - b[0], c[1] - b[1]], dtype=float)
    return _angle_between_vectors_degrees(ab, cb)


def _get_reference_vertex_priority_sets(
    ref_borders: List[LineString], angle_threshold_degrees: float
) -> Tuple[set, set]:
    """
    Build coordinate sets for prioritized reference vertices:
    1) end vertices of open lines
    2) angle vertices with interior angle <= threshold
    """
    end_vertices = set()
    angle_vertices = set()

    for border in ref_borders:
        if border is None or border.is_empty or border.geom_type == "Point":
            continue
        coords = get_coordinates(border)
        if len(coords) < 2:
            continue

        is_closed = bool(np.all(coords[0] == coords[-1]))
        unique_coords = coords[:-1] if is_closed else coords
        n = len(unique_coords)
        if n < 2:
            continue

        coord_list = unique_coords.tolist()
        if not is_closed:
            end_vertices.add(tuple(coord_list[0]))
            end_vertices.add(tuple(coord_list[-1]))

        if n < 3:
            continue

        # The angle at every vertex at once (vectors to the previous and the
        # next vertex); angles within 1e-6 degrees of the threshold are
        # computed again one by one, so that rounding never decides.
        indices = np.arange(n) if is_closed else np.arange(1, n - 1)
        here = unique_coords[indices]
        ab = unique_coords[(indices - 1) % n] - here
        cb = unique_coords[(indices + 1) % n] - here
        norm_a = np.sqrt(ab[:, 0] * ab[:, 0] + ab[:, 1] * ab[:, 1])
        norm_b = np.sqrt(cb[:, 0] * cb[:, 0] + cb[:, 1] * cb[:, 1])
        degenerate = (norm_a == 0.0) | (norm_b == 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            cos_theta = (ab[:, 0] * cb[:, 0] + ab[:, 1] * cb[:, 1]) / (norm_a * norm_b)
        angles = np.degrees(np.arccos(np.clip(cos_theta, -1.0, 1.0)))
        angles[degenerate] = 180.0
        near = np.abs(angles - angle_threshold_degrees) <= 1e-6
        for k in np.flatnonzero(near):
            i = int(indices[k])
            angles[k] = _vertex_angle_degrees(
                coord_list[(i - 1) % n], coord_list[i], coord_list[(i + 1) % n]
            )
        for k in np.flatnonzero(angles <= angle_threshold_degrees):
            angle_vertices.add(tuple(coord_list[int(indices[k])]))

    return end_vertices, angle_vertices


def _get_sublinestring_coordinates(
    p_end,
    p_end_snapped,
    p_start,
    p_start_snapped,
    ref_borders,
    ref_lines_tree,
    tolerance,
):
    coordinates = []
    if p_start_snapped == p_end_snapped:
        return coordinates
    reference_border, distance = _closest_line_fast(ref_borders, ref_lines_tree, p_end)
    if reference_border is None or reference_border.is_empty:
        return coordinates
    distance_start_end = p_start.distance(p_end)
    line_substring = _get_line_substring(
        reference_border, p_start_snapped, p_end_snapped, distance_start_end
    )
    if line_substring is None or line_substring.is_empty:
        return coordinates
    (sx, sy), (ex, ey) = p_start.coords[0], p_end.coords[0]
    for line in list(to_multi(line_substring).geoms):
        for p in line.coords:
            # (distance to p_start + distance to p_end) / 2, as Point.distance
            if (
                _point_distance(p[0], p[1], sx, sy)
                + _point_distance(p[0], p[1], ex, ey)
            ) / 2 <= tolerance:
                coordinates.append(p)
    return coordinates


def _closest_line_fast(lines, lines_tree, point):
    if not lines:
        return None, -1
    if lines_tree is None:
        return closest_line(lines, point)
    nearest = lines_tree.nearest(point)
    if nearest is None:
        return None, -1
    if isinstance(nearest, (int, np.integer)):
        line = lines[int(nearest)]
    else:
        line = nearest
    return line, line.distance(point)


def _get_line_substring(
    reference_border, p_start_snapped, p_end_snapped, distance_start_end
):
    if (
        reference_border is None
        or reference_border.is_empty
        or reference_border.geom_type
        not in ["LinearRing", "LineString", "MultiLineString"]
    ):
        return reference_border
    start_fraction = reference_border.project(p_start_snapped, normalized=True)
    end_fraction = reference_border.project(p_end_snapped, normalized=True)
    line_substring = substring(
        reference_border,
        start_dist=start_fraction,
        end_dist=end_fraction,
        normalized=True,
    )
    if line_substring.length > 1.5 * distance_start_end:

        if start_fraction < end_fraction:
            subline_a = substring(
                reference_border, start_dist=start_fraction, end_dist=0, normalized=True
            )
            subline_b = substring(
                reference_border, start_dist=100, end_dist=end_fraction, normalized=True
            )
        else:
            subline_a = substring(
                reference_border,
                start_dist=start_fraction,
                end_dist=100,
                normalized=True,
            )
            subline_b = substring(
                reference_border, start_dist=0, end_dist=end_fraction, normalized=True
            )

        sublines = [s for s in [subline_a, subline_b] if s.geom_type == "LineString"]
        line_substring_2 = line_merge(MultiLineString(sublines))
        if (
            line_substring_2.length < line_substring.length
            and line_substring_2.geom_type == "LineString"
        ):
            line_substring = line_substring_2
        if line_substring.length > 3 * distance_start_end:
            line_substring = LineString([p_start_snapped, p_end_snapped])
    return line_substring


def _get_snapped_point(
    point: Point,
    ref_line: LineString,
    ref_coords_tree: STRtree,
    ref_vertices_objs: List[Point],
    snap_strategy: str,
    tolerance: float,
    end_vertices: set = None,
    angle_vertices: set = None,
    nearest_on_line: "_NearestOnLines" = None,
) -> Tuple[Point, bool, bool]:
    """
    Determines the nearest point to the input from a reference line or spatial tree.

    This function optimizes the snapping process by using a pre-computed STRtree
    for vertex lookups and compares distances between the nearest point on a
    line versus the nearest vertex to determine the best snapping candidate.

    Parameters
    ----------
    point : Point
        The source point to be snapped.
    ref_line : LineString
        The reference line geometry to snap onto.
    ref_coords_tree : STRtree
        A spatial index tree containing the reference vertices for fast lookup.
    ref_vertices_objs : list of Point
        The original list of Point objects used to build the STRtree,
        required for index-based lookups in certain Shapely versions.
    snap_strategy : str
        The snapping logic to apply (e.g., 'PREFER_VERTICES', 'ONLY_VERTICES').
    tolerance : float
        The maximum distance allowed for a successful snap.

    Returns
    -------
    p_snapped : Point
        The resulting point (either the original, or the snapped location).
    snapped : bool
        True if the point was moved/snapped within the tolerance.
    is_vertex : bool
        True if the point was snapped specifically to a vertex.
    """
    p_nearest_line = None
    p_nearest_vertex = None
    dist_line = float("inf")
    dist_vertex = float("inf")

    # 1. Check proximity to the reference line
    if not ref_line.is_empty:
        # p_on_line is the projection of the point onto the line
        if nearest_on_line is not None:
            p_on_line = nearest_on_line.point(point)
        else:
            p_on_line, _ = nearest_points(ref_line, point)
        dist_line = p_on_line.distance(point)
        p_nearest_line = p_on_line

    # 2. Check proximity to vertices using the STRtree index
    if ref_coords_tree is not None:
        if snap_strategy == SnapStrategy.PREFER_ENDS_AND_ANGLES:
            candidate_vertices = []
            try:
                hits = ref_coords_tree.query(
                    point, predicate="dwithin", distance=tolerance
                )
                for h in hits:
                    if isinstance(h, (int, np.integer)):
                        candidate_vertices.append(ref_vertices_objs[int(h)])
                    else:
                        candidate_vertices.append(h)
            except Exception:
                pass

            if candidate_vertices:
                end_vertices = end_vertices or set()
                angle_vertices = angle_vertices or set()

                def _priority(candidate: Point):
                    coord = _as_coord_tuple(candidate)
                    if coord in end_vertices:
                        rank = 0
                    elif coord in angle_vertices:
                        rank = 1
                    else:
                        rank = 2
                    return rank, float(candidate.distance(point))

                p_nearest_vertex = min(candidate_vertices, key=_priority)
                dist_vertex = p_nearest_vertex.distance(point)
            else:
                result = ref_coords_tree.nearest(point)
                if isinstance(result, (int, np.integer)):
                    p_nearest_vertex = ref_vertices_objs[result]
                else:
                    p_nearest_vertex = result
                dist_vertex = p_nearest_vertex.distance(point)
        else:
            result = ref_coords_tree.nearest(point)

            # Handle index-based return (Shapely < 2.0 or specific configurations)
            # vs object-based return (Shapely 2.0+)
            if isinstance(result, (int, np.integer)):
                p_nearest_vertex = ref_vertices_objs[result]
            else:
                p_nearest_vertex = result

            dist_vertex = p_nearest_vertex.distance(point)

    # 3. Determine the closest candidate across both features
    # Start with the line as the candidate, override if vertex is closer
    p_final_nearest = p_nearest_line
    if dist_vertex < dist_line:
        p_final_nearest = p_nearest_vertex

    # 4. Apply the snapping strategy rules
    return _snapped_point_by_snapstrategy(
        point, p_final_nearest, p_nearest_vertex, snap_strategy, tolerance
    )


def _snapped_point_by_snapstrategy(
    p, p_nearest, p_nearest_vertices, snap_strategy, tolerance
):
    p_snapped = p
    snapped = False
    ref_vertices = False
    if p_nearest is None:
        return p_snapped, snapped, ref_vertices
    if snap_strategy == SnapStrategy.NO_PREFERENCE:
        if p.distance(p_nearest) <= tolerance:
            p_snapped = p_nearest
            snapped = True
        else:
            p_snapped = p
    elif snap_strategy == SnapStrategy.ONLY_VERTICES:
        if (
            p_nearest_vertices is not None
            and p.distance(p_nearest_vertices) <= tolerance
        ):
            p_snapped = p_nearest_vertices
            snapped = True
            ref_vertices = True
        else:
            p_snapped = p
    elif snap_strategy == SnapStrategy.PREFER_VERTICES:
        if (
            p_nearest_vertices is not None
            and p.distance(p_nearest_vertices) <= tolerance
        ):
            p_snapped = p_nearest_vertices
            snapped = True
            ref_vertices = True
        elif p.distance(p_nearest) <= tolerance:
            p_snapped = p_nearest
            snapped = True
        else:
            p_snapped = p
    elif snap_strategy == SnapStrategy.PREFER_ENDS_AND_ANGLES:
        if (
            p_nearest_vertices is not None
            and p.distance(p_nearest_vertices) <= tolerance
        ):
            p_snapped = p_nearest_vertices
            snapped = True
            ref_vertices = True
        elif p.distance(p_nearest) <= tolerance:
            p_snapped = p_nearest
            snapped = True
        else:
            p_snapped = p
    return p_snapped, snapped, ref_vertices
