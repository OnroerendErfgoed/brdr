"""Processing-area side of `BaseProcessor`: scoping a geometry to an area."""

from shapely import GeometryCollection
from shapely import MultiLineString
from shapely import MultiPolygon
from shapely import Point
from shapely import Polygon
from shapely import buffer as shapely_buffer
from shapely import get_dimensions
from shapely import get_parts
from shapely import line_merge
from shapely.geometry.base import BaseGeometry
from shapely.geometry.linestring import LineString

from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import ProcessRemark
from brdr.geometry.operations import buffer_neg
from brdr.geometry.operations import buffer_pos
from brdr.geometry.validity import ensure_valid
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_intersects
from brdr.geometry.operations import safe_unary_union
from brdr.typings import ProcessResult
from brdr.utils.common import union_process_result


class ProcessingAreaMixin:
    """Scoping to a ``processing_area``, mixed into `BaseProcessor`."""

    @staticmethod
    def _normalize_processing_area(
        processing_area: BaseGeometry | None,
    ) -> BaseGeometry | None:
        if processing_area is None:
            return None
        processing_area_valid = ensure_valid(processing_area)
        if processing_area_valid is None or processing_area_valid.is_empty:
            return None
        return processing_area_valid

    @staticmethod
    def _valid_geometry_or_empty(geometry: BaseGeometry | None) -> BaseGeometry:
        if geometry is None:
            return GeometryCollection()
        geometry = ensure_valid(geometry)
        if geometry is None:
            return GeometryCollection()
        return geometry

    @staticmethod
    def _parts_like(geometry: BaseGeometry, input_geometry: BaseGeometry):
        """
        Only the parts of ``geometry`` with the dimension of ``input_geometry``.

        Cutting a very narrow part of a polygon (a spike) or a line at the
        edge of the processing area can collapse it into a lower-dimensional
        leftover (a line, a point). Those are no part of the result: they
        made the part to process a GeometryCollection (which the processors
        refuse: no result) or stayed behind as loose lines or points. A
        degenerate part (a line of length 0, a polygon of area 0) is no part
        of the result either.
        """
        dimension = get_dimensions(input_geometry)
        parts = list(get_parts(geometry))
        kept = [
            part
            for part in parts
            if not part.is_empty
            and get_dimensions(part) == dimension
            and (
                dimension == 0
                or (dimension == 1 and part.length > 0)
                or (dimension == 2 and part.area > 0)
            )
        ]
        if len(kept) == len(parts):
            return geometry
        if not kept:
            return GeometryCollection()
        return safe_unary_union(kept)

    def _area_with_edge_lines(
        self,
        processing_area: BaseGeometry,
        input_geometry: BaseGeometry,
        context_distance: float,
        edge_tolerance: float,
    ) -> BaseGeometry:
        """
        The processing area, extended around the parts of a line that run
        along its boundary.

        A line that follows the area boundary (the area drawn along the same
        parcel border) is neither clearly inside nor outside: the aligned
        part was cut off as soon as it moved just outside the area, and the
        original part was dropped as lying on the area: a gap. Such parts are
        processed too: the area is extended around them by the context
        distance (the farthest the line can move).
        """
        band = buffer_pos(processing_area.boundary, edge_tolerance)
        along = [
            part
            for part in get_parts(safe_intersection(input_geometry, band))
            if isinstance(part, LineString)
            and part.length > 2 * edge_tolerance + context_distance
        ]
        if not along:
            return processing_area
        extension = shapely_buffer(
            MultiLineString(along), context_distance, cap_style="flat"
        )
        return self._valid_geometry_or_empty(
            safe_unary_union([processing_area, extension])
        )

    def _processing_context_distance(
        self, relevant_distance: float, correction_distance: float
    ) -> float:
        try:
            return max(0.0, float(relevant_distance)) * float(
                self.config.buffer_multiplication_factor
            ) + max(0.0, float(correction_distance))
        except (TypeError, ValueError):
            return 0.0

    def _processing_work_area(
        self,
        processing_area: BaseGeometry,
        relevant_distance: float,
        correction_distance: float,
        mitre_limit: float,
        reference_data=None,
    ) -> BaseGeometry:
        """
        The part of the thematic geometry that is processed for a processing area.

        The processing area plus a context band. The geometry is cut at the edge
        of the work area, so that edge must not influence the result inside the
        processing area. A reference polygon crossing the cut would get a
        different overlap (and so possibly another keep/drop decision for the
        whole polygon, also deep inside the processing area). Therefore the
        work area also contains the complete reference polygons that touch the
        processing area (plus context band), with a context band around them.
        """
        context_distance = self._processing_context_distance(
            relevant_distance, correction_distance
        )
        if context_distance <= 0:
            return processing_area
        work_area = self._valid_geometry_or_empty(
            buffer_pos(
                processing_area,
                context_distance,
                mitre_limit=mitre_limit,
            )
        )
        if work_area.is_empty:
            return processing_area
        if reference_data is not None and len(reference_data.features) > 0:
            near_ids = reference_data.items.take(
                reference_data.tree.query(work_area, predicate="intersects")
            )
            near_polygons = [
                reference_data[k].geometry
                for k in near_ids
                if isinstance(reference_data[k].geometry, (Polygon, MultiPolygon))
            ]
            if near_polygons:
                extended = self._valid_geometry_or_empty(
                    buffer_pos(
                        safe_unary_union([work_area] + near_polygons),
                        context_distance,
                        mitre_limit=mitre_limit,
                    )
                )
                if not extended.is_empty:
                    work_area = extended
        return work_area

    @staticmethod
    def _connect_line_seams(
        committed_in: BaseGeometry,
        scoped_out: BaseGeometry,
        processing_area: BaseGeometry,
        correction_distance: float,
        max_gap: float,
    ) -> BaseGeometry:
        """
        Join the aligned part inside a processing area to the unchanged part
        outside it.

        The aligned part is cut where the *aligned* line crosses the area
        boundary, the unchanged part where the *original* line crosses it, so
        the pieces do not share their end points. Each end point of the
        unchanged part on the area boundary is paired with the nearest end point
        of the aligned part on the boundary (closest pairs first): within
        `correction_distance` the aligned end point is moved onto it, otherwise
        (up to `max_gap`) a connecting segment is added. The unchanged part is
        never modified.
        """
        boundary = processing_area.boundary
        on_edge = max(correction_distance, 1e-6)

        def merged_lines(geometry):
            # Only the linear parts (an intersection can add touching points).
            lines = [
                g
                for g in get_parts(geometry)
                if isinstance(g, LineString) and not g.is_empty
            ]
            return list(get_parts(line_merge(MultiLineString(lines)))) if lines else []

        inside = [list(g.coords) for g in merged_lines(committed_in)]
        outside = merged_lines(scoped_out)
        if not inside or not outside:
            return safe_unary_union([committed_in, scoped_out])

        def edge_ends(parts_coords):
            ends = []
            for i, coords in enumerate(parts_coords):
                for pos in (0, -1):
                    pt = Point(coords[pos])
                    if pt.distance(boundary) <= on_edge:
                        ends.append((i, pos, pt))
            return ends

        in_ends = edge_ends(inside)
        out_ends = edge_ends([list(g.coords) for g in outside])
        # Pair end points globally, closest pairs first, each end point once
        # (a line can cross the area boundary several times close together).
        pairs = sorted(
            (in_end[2].distance(out_end[2]), a, b)
            for a, in_end in enumerate(in_ends)
            for b, out_end in enumerate(out_ends)
        )
        connectors = []
        used_in, used_out = set(), set()
        for gap, a, b in pairs:
            if gap > max_gap:
                break
            if a in used_in or b in used_out:
                continue
            i, pos, p = in_ends[a]
            q = out_ends[b][2]
            if gap <= correction_distance:
                inside[i][pos] = (q.x, q.y)
            else:
                connectors.append(LineString([(p.x, p.y), (q.x, q.y)]))
            used_in.add(a)
            used_out.add(b)

        # An unchanged piece that ends on the boundary where the aligned line
        # stops just before it (e.g. the original end point lies just outside
        # the area): connect it to the nearest free end of the aligned line.
        free_ends = []
        for i, coords in enumerate(inside):
            for pos in (0, -1):
                pt = Point(coords[pos])
                if pt.distance(boundary) > on_edge:
                    free_ends.append((i, pos, pt))
        used_free = set()
        pairs = sorted(
            (free_end[2].distance(out_ends[b][2]), a, b)
            for a, free_end in enumerate(free_ends)
            for b in range(len(out_ends))
            if b not in used_out
        )
        for gap, a, b in pairs:
            if gap > max_gap:
                break
            if a in used_free or b in used_out:
                continue
            p, q = free_ends[a][2], out_ends[b][2]
            connectors.append(LineString([(p.x, p.y), (q.x, q.y)]))
            used_free.add(a)
            used_out.add(b)

        # Aligned fragments that run from area boundary to area boundary but
        # connect to nothing outside (the aligned line poking into the area
        # where the original does not run) are dropped.
        connected = {in_ends[a][0] for a in used_in} | {
            free_ends[a][0] for a in used_free
        }
        kept_inside = [
            LineString(c)
            for i, c in enumerate(inside)
            if i in connected or len(edge_ends([c])) < 2
        ]
        lines = kept_inside + outside + connectors
        return line_merge(safe_unary_union(lines))

    def _process_with_processing_area(
        self,
        *,
        input_geometry: BaseGeometry,
        processing_area: BaseGeometry | None,
        relevant_distance: float,
        mitre_limit: float,
        correction_distance: float,
        scoped_processor,
        reference_data=None,
    ) -> ProcessResult:
        """
        Processes only the part of `input_geometry` inside `processing_area`.

        The geometry is clipped to a work area (the processing area plus a
        context band and the whole reference polygons touching it), processed
        with `scoped_processor`, and the result is clipped back to the
        processing area. Outside the area the input is kept unchanged; lines
        are reconnected at the area boundary (see `_connect_line_seams`).
        """
        processing_area_valid = self._normalize_processing_area(processing_area)
        if processing_area_valid is None:
            return union_process_result(scoped_processor(input_geometry))

        if not safe_intersects(input_geometry, processing_area_valid):
            process_result = ProcessResult()
            process_result["result"] = input_geometry
            process_result["properties"] = {
                REMARK_FIELD_NAME: [ProcessRemark.RESULT_UNCHANGED]
            }
            return union_process_result(process_result)

        is_polygonal = isinstance(input_geometry, (Polygon, MultiPolygon))
        is_lineal = isinstance(input_geometry, (LineString, MultiLineString))
        if is_lineal:
            context_distance = self._processing_context_distance(
                relevant_distance, correction_distance
            )
            processing_area_valid = self._area_with_edge_lines(
                processing_area_valid,
                input_geometry,
                context_distance,
                # The line is not aligned yet: it can lie beside the parcel
                # border the area follows. Measured on GRB parcels:
                # half the relevant distance removes the gaps, a smaller
                # tolerance leaves most of them.
                edge_tolerance=max(
                    0.5 * float(relevant_distance), correction_distance, 1e-6
                ),
            )
        work_area = self._processing_work_area(
            processing_area_valid,
            relevant_distance,
            correction_distance,
            mitre_limit,
            reference_data=reference_data,
        )
        scoped_in = self._valid_geometry_or_empty(
            safe_intersection(input_geometry, work_area)
        )
        scoped_out = self._valid_geometry_or_empty(
            safe_difference(input_geometry, processing_area_valid)
        )
        if is_polygonal or is_lineal:
            scoped_in = self._parts_like(scoped_in, input_geometry)
            scoped_out = self._parts_like(scoped_out, input_geometry)
        scoped_result = None

        if scoped_in.is_empty:
            merged_result = input_geometry
        else:
            scoped_result = scoped_processor(scoped_in)
            aligned_in = self._valid_geometry_or_empty(
                (scoped_result or {}).get("result")
            )
            committed_in = self._valid_geometry_or_empty(
                safe_intersection(aligned_in, processing_area_valid)
            )
            if is_polygonal or is_lineal:
                committed_in = self._parts_like(committed_in, input_geometry)
            if is_lineal and not committed_in.is_empty and not scoped_out.is_empty:
                merged_result = self._valid_geometry_or_empty(
                    self._connect_line_seams(
                        committed_in,
                        scoped_out,
                        processing_area_valid,
                        correction_distance,
                        max_gap=5
                        * self._processing_context_distance(
                            relevant_distance, correction_distance
                        ),
                    )
                )
            else:
                merged_result = self._valid_geometry_or_empty(
                    safe_unary_union([committed_in, scoped_out])
                )
                if is_polygonal:
                    # The inside and outside parts are cut at the area
                    # boundary in two separate overlays, so their common
                    # edge does not coincide exactly: hairline holes and
                    # slivers along the seam. Clean them like the
                    # post-processing does (`_smooth_geom`): positive,
                    # negative and positive buffer with correction_distance.
                    merged_result = self._valid_geometry_or_empty(
                        buffer_pos(
                            buffer_neg(
                                buffer_pos(
                                    self._parts_like(merged_result, input_geometry),
                                    correction_distance,
                                    mitre_limit=mitre_limit,
                                ),
                                2 * correction_distance,
                                mitre_limit=mitre_limit,
                            ),
                            correction_distance,
                            mitre_limit=mitre_limit,
                        )
                    )
                    # The smoothing may remove narrow parts outside the area
                    # (spikes, slivers of the original): add the original
                    # part outside the area back, so nothing outside it is
                    # lost. The union with the smoothed result (one piece)
                    # adds no new seam along the area boundary.
                    if not scoped_out.is_empty:
                        merged_result = self._valid_geometry_or_empty(
                            safe_unary_union([merged_result, scoped_out])
                        )

        if is_lineal and not merged_result.is_empty:
            merged_result = self._parts_like(merged_result, input_geometry)
            # Pieces shorter than correction_distance are noise of the
            # clipped processing (e.g. a stub at a vertex), as slivers
            # narrower than correction_distance are for polygons.
            pieces = list(get_parts(merged_result))
            long_pieces = [p for p in pieces if p.length >= correction_distance]
            if long_pieces and len(long_pieces) < len(pieces):
                merged_result = line_merge(safe_unary_union(long_pieces))

        if merged_result.is_empty:
            process_result = ProcessResult()
            process_result["result"] = merged_result
            process_result["properties"] = {
                REMARK_FIELD_NAME: [ProcessRemark.INVALID_EMPTY_RETURNED]
            }
            return union_process_result(process_result)

        scoped_remarks = ((scoped_result or {}).get("properties") or {}).get(
            REMARK_FIELD_NAME, []
        )
        result_diff_plus = self._valid_geometry_or_empty(
            safe_difference(merged_result, input_geometry)
        )
        result_diff_min = self._valid_geometry_or_empty(
            safe_difference(input_geometry, merged_result)
        )
        result_diff = self._valid_geometry_or_empty(
            safe_unary_union([result_diff_plus, result_diff_min])
        )
        process_result = ProcessResult()
        process_result["result"] = merged_result
        process_result["result_diff"] = result_diff
        process_result["result_diff_plus"] = result_diff_plus
        process_result["result_diff_min"] = result_diff_min
        process_result["result_relevant_intersection"] = GeometryCollection()
        process_result["result_relevant_diff"] = GeometryCollection()
        process_result["properties"] = {REMARK_FIELD_NAME: list(scoped_remarks)}
        return union_process_result(process_result)
