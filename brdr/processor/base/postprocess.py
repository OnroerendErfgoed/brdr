"""Post-processing side of `BaseProcessor`: cleaning the raw result."""

from typing import List

from shapely import GeometryCollection
from shapely import get_parts
from shapely import normalize
from shapely import remove_repeated_points
from shapely.geometry.base import BaseGeometry

from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessRemark
from brdr.geometry.operations import buffer_neg
from brdr.geometry.operations import buffer_neg_pos
from brdr.geometry.operations import buffer_pos
from brdr.geometry.validity import ensure_valid
from brdr.geometry.shapes import fill_and_remove_gaps
from brdr.geometry.shapes import get_shape_index
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_symmetric_difference
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.operations import safe_union
from brdr.geometry.convert import to_multi
from brdr.typings import ProcessResult
from brdr.utils.common import union_process_result
from brdr.processor.base._helpers import _ring_as_line
from brdr.processor.base._helpers import _EQUALITY_CACHE

# Geometry types without a polygonal cleanup: only their differences are calculated.
_NON_POLYGONAL_TYPES = (
    "Point",
    "MultiPoint",
    "LineString",
    "MultiLineString",
    "GeometryCollection",
)


class _GeomCleanup:
    """
    Memoised smoothing and denoising for one `_postprocess_preresult` call
    (the same cleanup chains are repeated inside one call).
    """

    def __init__(self, mitre_limit: float):
        self.mitre_limit = mitre_limit
        self._smooth_cache: dict = {}
        self._denoise_cache: dict = {}

    def _key(self, geom: BaseGeometry, dist: float) -> tuple[bytes, float, float]:
        # Use geometry content (WKB) instead of object identity to avoid
        # accidental cache hits when Python reuses object ids.
        return (geom.wkb, float(dist), float(self.mitre_limit))

    def _smooth_geom(self, geom: BaseGeometry, dist: float) -> BaseGeometry:
        """Grow, shrink and grow by ``dist``: removes spikes and thin slivers."""
        key = self._key(geom, dist)
        cached = self._smooth_cache.get(key)
        if cached is not None:
            return cached
        out = buffer_pos(
            buffer_neg(
                buffer_pos(geom, dist, mitre_limit=self.mitre_limit),
                2 * dist,
                mitre_limit=self.mitre_limit,
            ),
            dist,
            mitre_limit=self.mitre_limit,
        )
        self._smooth_cache[key] = out
        return out

    def _denoise_geom(self, geom: BaseGeometry, dist: float) -> BaseGeometry:
        """Shrink then grow by ``dist``: removes parts narrower than ``2 * dist``."""
        key = self._key(geom, dist)
        cached = self._denoise_cache.get(key)
        if cached is not None:
            return cached
        out = buffer_pos(
            buffer_neg(
                geom,
                dist,
                mitre_limit=self.mitre_limit,
            ),
            dist,
            mitre_limit=self.mitre_limit,
        )
        self._denoise_cache[key] = out
        return out


class PostprocessMixin:
    """Cleaning of the raw result, mixed into `BaseProcessor`."""

    def _postprocess_preresult(
        self,
        geom_preresult: BaseGeometry,
        geom_thematic: BaseGeometry,
        relevant_intersection: BaseGeometry,
        relevant_diff: BaseGeometry,
        relevant_distance: float,
        reference_union: BaseGeometry,
        mitre_limit: float,
        correction_distance: float,
    ) -> ProcessResult:
        """
        Refines the initial alignment result through a cleaning pipeline.

        This method applies a series of geometric corrections to ensure the output
        is valid, free of slivers, and respects the specified tolerances.

        Parameters
        ----------
        geom_preresult : BaseGeometry
            The raw geometry result from the alignment engine.
        geom_thematic : BaseGeometry
            The original input geometry.
        relevant_intersection : BaseGeometry
            The intersection part relevant to the alignment.
        relevant_diff : BaseGeometry
            The difference part relevant to the alignment.
        relevant_distance : float
            The maximum search distance used.
        reference_union : BaseGeometry
            The (local) union of the reference features near the geometry,
            for clipping/context.
        mitre_limit : float
            Limit for sharp corners in buffering.
        correction_distance : float
            Small distance for noise reduction.

        Returns
        -------
        ProcessResult
            A dictionary containing the cleaned 'result' and its differences
            compared to the original input.

        Notes
        -----
        The post-processing pipeline performs the following steps:
        1. **Empty Check**: Returns empty collection if result is null.
        2. **Type Validation**: Ensures geometry type remains consistent.
        3. **Stability Checks**: Reverts to original if it's a circle or unchanged.
        4. **Smoothing**: Removes spikes and slivers thinner than
           `2 * correction_distance` (grow, shrink, grow by `correction_distance`).
        5. **Undo wide changes**: Additions and removals that survive a negative
           then positive buffer of `relevant_distance / 2` (those wider than the
           relevant distance) are reverted; only narrower changes remain.
        6. **Hole Filling**: Fills holes and drops extra parts whose width is
           below `relevant_distance` (`fill_and_remove_gaps` with
           `relevant_distance / 2`), then smooths again and makes the geometry valid.
        7. **Diff Calculation**: Generates `result_diff`, `result_diff_plus` and
           `result_diff_min`, denoised by `correction_distance`.

        Points and lines skip steps 3-6: only the differences are calculated.



        ```{mermaid}
        graph TD
            Pre[Pre-result] --> Valid{Is Valid?}
            Valid -- No --> Empty[Return Empty]
            Valid -- Yes --> Circle{Is Circle?}
            Circle -- Yes --> Orig[Return Original]
            Circle -- No --> Same{Unchanged?}
            Same -- Yes --> Orig
            Same -- No --> Clean[Smooth]
            Clean --> Wide[Undo changes wider than rd]
            Wide --> Holes[Fill holes, drop narrow parts]
            Holes --> Diff[Calculate Differences]
            Diff --> Final[ProcessResult]
        ```
        """
        remarks = []
        # Local memoization for expensive repeated cleanup chains inside one call.
        cleanup = _GeomCleanup(mitre_limit)

        geom_preresult, geom_thematic = self._validate_preresult(
            geom_preresult, geom_thematic, remarks
        )

        if geom_preresult.geom_type in _NON_POLYGONAL_TYPES:
            return self._postprocess_non_polygonal(
                geom_preresult=geom_preresult,
                geom_thematic=geom_thematic,
                relevant_intersection=relevant_intersection,
                relevant_diff=relevant_diff,
                reference_union=reference_union,
                correction_distance=correction_distance,
                remarks=remarks,
            )

        buffer_distance = relevant_distance / 2
        geom_thematic_for_add_delete, geom_preresult = (
            self._restrict_to_polygonal_reference(
                geom_preresult, geom_thematic, reference_union
            )
        )

        unchanged = self._input_if_circle_or_unchanged(
            geom_preresult,
            geom_thematic,
            correction_distance=correction_distance,
            mitre_limit=mitre_limit,
            remarks=remarks,
        )
        if unchanged is not None:
            return unchanged

        geom_thematic_result = self._clean_polygonal_result(
            geom_preresult,
            geom_thematic_for_add_delete,
            buffer_distance=buffer_distance,
            correction_distance=correction_distance,
            mitre_limit=mitre_limit,
            cleanup=cleanup,
            remarks=remarks,
        )

        geom_result_diff = cleanup._denoise_geom(
            safe_symmetric_difference(geom_thematic_result, geom_thematic),
            correction_distance,
        )
        geom_result_diff_plus = cleanup._denoise_geom(
            safe_difference(geom_thematic_result, geom_thematic),
            correction_distance,
        )
        geom_result_diff_min = cleanup._denoise_geom(
            safe_difference(geom_thematic, geom_thematic_result),
            correction_distance,
        )

        return union_process_result(
            {
                "result": geom_thematic_result,
                "result_diff": geom_result_diff,
                "result_diff_plus": geom_result_diff_plus,
                "result_diff_min": geom_result_diff_min,
                "result_relevant_intersection": relevant_intersection,
                "result_relevant_diff": relevant_diff,
                "properties": {REMARK_FIELD_NAME: remarks},
            }
        )

    def _validate_preresult(
        self,
        geom_preresult: BaseGeometry,
        geom_thematic: BaseGeometry,
        remarks: list,
    ) -> tuple[BaseGeometry, BaseGeometry]:
        """
        Step 1-2 of `_postprocess_preresult`: normalise rings and apply the strict
        fallback rule (an empty or type-mismatched pre-result becomes an empty
        collection, with a remark appended to ``remarks``).
        """
        geom_preresult = _ring_as_line(geom_preresult)
        geom_thematic = ensure_valid(_ring_as_line(geom_thematic))
        if geom_preresult is None or geom_preresult.is_empty:
            # Strict fallback rule: invalid pre-results return empty geometry.
            geom_preresult = GeometryCollection()
            remark = ProcessRemark.INVALID_EMPTY_RETURNED
            remarks.append(remark)
            self.logger.feedback_warning(remark)

        elif to_multi(geom_preresult).geom_type != to_multi(geom_thematic).geom_type:
            # Strict fallback rule: type-mismatch pre-results return empty geometry.
            geom_preresult = GeometryCollection()
            remark = ProcessRemark.INVALID_EMPTY_RETURNED
            remarks.append(remark)
            self.logger.feedback_warning(remark)
        return geom_preresult, geom_thematic

    def _postprocess_non_polygonal(
        self,
        geom_preresult: BaseGeometry,
        geom_thematic: BaseGeometry,
        relevant_intersection: BaseGeometry,
        relevant_diff: BaseGeometry,
        reference_union: BaseGeometry,
        correction_distance: float,
        remarks: list,
    ) -> ProcessResult:
        """
        Points, lines and empty results skip the cleaning steps: only the
        differences are calculated.
        """
        geom_thematic_for_diff = geom_thematic
        geom_preresult_for_diff = geom_preresult
        polygonal_reference_union = self._get_polygonal_reference_union_cached(
            reference_union
        )
        if (
            self.config.od_strategy == OpenDomainStrategy.EXCLUDE
            and not polygonal_reference_union.is_empty
        ):
            geom_thematic_for_diff = safe_intersection(
                geom_thematic_for_diff, polygonal_reference_union
            )
            geom_preresult_for_diff = safe_intersection(
                geom_preresult_for_diff, polygonal_reference_union
            )
            if geom_thematic_for_diff is None:
                geom_thematic_for_diff = GeometryCollection()
            if geom_preresult_for_diff is None:
                geom_preresult_for_diff = GeometryCollection()
        result_diff_plus = safe_difference(
            geom_preresult_for_diff,
            buffer_pos(geom_thematic_for_diff, correction_distance),
        )
        result_diff_min = safe_difference(
            geom_thematic_for_diff,
            buffer_pos(geom_preresult_for_diff, correction_distance),
        )
        result_diff = safe_unary_union([result_diff_plus, result_diff_min])
        return union_process_result(
            {
                "result": geom_preresult_for_diff,
                "result_diff": result_diff,
                "result_diff_plus": result_diff_plus,
                "result_diff_min": result_diff_min,
                "result_relevant_intersection": relevant_intersection,
                "result_relevant_diff": relevant_diff,
                "properties": {REMARK_FIELD_NAME: remarks},
            }
        )

    def _restrict_to_polygonal_reference(
        self,
        geom_preresult: BaseGeometry,
        geom_thematic: BaseGeometry,
        reference_union: BaseGeometry,
    ) -> tuple[BaseGeometry, BaseGeometry]:
        """
        With ``OpenDomainStrategy.EXCLUDE`` the thematic geometry (used for the
        added/removed parts) and the pre-result are clipped to the polygonal
        reference. Returns ``(geom_thematic_for_add_delete, geom_preresult)``.
        """
        geom_thematic_for_add_delete = geom_thematic
        polygonal_reference_union = self._get_polygonal_reference_union_cached(
            reference_union
        )

        if (
            self.config.od_strategy == OpenDomainStrategy.EXCLUDE
            and not polygonal_reference_union.is_empty
        ):
            geom_thematic_for_add_delete = safe_intersection(
                geom_thematic_for_add_delete, polygonal_reference_union
            )
            geom_preresult = safe_intersection(
                geom_preresult, polygonal_reference_union
            )
        return geom_thematic_for_add_delete, geom_preresult

    def _input_if_circle_or_unchanged(
        self,
        geom_preresult: BaseGeometry,
        geom_thematic: BaseGeometry,
        correction_distance: float,
        mitre_limit: float,
        remarks: list,
    ) -> ProcessResult | None:
        """
        Step 3 of `_postprocess_preresult` (stability checks): the input itself
        as the result when it is a circle or the pre-result equals it, else None.
        """
        if geom_thematic is None or geom_thematic.is_empty:
            return None
        if (
            get_shape_index(geom_thematic.area, geom_thematic.length)
            > self.config.threshold_circle_ratio
        ):
            remark = ProcessRemark.INPUT_CIRCLE
            remarks.append(remark)
            self.logger.feedback_debug(remark)
            return union_process_result(
                {
                    "result": geom_thematic,
                    "properties": {REMARK_FIELD_NAME: remarks},
                }
            )

        if _EQUALITY_CACHE.equal(
            geom_preresult,
            geom_thematic,
            correction_distance=correction_distance,
            mitre_limit=mitre_limit,
        ):
            remark = ProcessRemark.RESULT_UNCHANGED
            remarks.append(remark)
            self.logger.feedback_debug(remark)
            return union_process_result(
                {
                    "result": geom_thematic,
                    "properties": {REMARK_FIELD_NAME: remarks},
                }
            )
        return None

    def _clean_polygonal_result(
        self,
        geom_preresult: BaseGeometry,
        geom_thematic_for_add_delete: BaseGeometry,
        buffer_distance: float,
        correction_distance: float,
        mitre_limit: float,
        cleanup: "_GeomCleanup",
        remarks: list,
    ) -> BaseGeometry:
        """
        Steps 4-6 of `_postprocess_preresult`: smooth, undo the changes wider than
        the relevant distance, fill holes and drop narrow parts, smooth again and
        make the geometry valid. A collapse to nothing gives an empty collection
        (with a remark appended to ``remarks``).
        """
        geom_thematic_dissolved = cleanup._smooth_geom(
            geom_preresult, correction_distance
        )

        geom_diff_add = safe_difference(
            geom_thematic_for_add_delete, geom_thematic_dissolved
        )
        geom_diff_delete = safe_difference(
            geom_thematic_dissolved, geom_thematic_for_add_delete
        )

        geom_diff_removed = safe_difference(
            geom_thematic_dissolved,
            safe_intersection(
                geom_diff_delete,
                buffer_neg_pos(
                    geom_diff_delete, buffer_distance, mitre_limit=mitre_limit
                ),
            ),
        )
        geom_diff_removed_added = safe_union(
            geom_diff_removed,
            safe_intersection(
                geom_diff_add,
                buffer_neg_pos(geom_diff_add, buffer_distance, mitre_limit=mitre_limit),
            ),
        )

        geom_thematic_preresult = cleanup._smooth_geom(
            geom_diff_removed_added, correction_distance
        )

        geom_thematic_cleaned_holes = fill_and_remove_gaps(
            geom_thematic_preresult, buffer_distance
        )

        geom_thematic_result = cleanup._smooth_geom(
            geom_thematic_cleaned_holes, correction_distance
        )
        geom_thematic_result = ensure_valid(
            remove_repeated_points(geom_thematic_result)
        )

        if geom_thematic_result is None or geom_thematic_result.is_empty:
            # Strict fallback rule: cleanup collapse returns empty geometry.
            geom_thematic_result = GeometryCollection()
            remark = ProcessRemark.INVALID_EMPTY_RETURNED
            remarks.append(remark)
            self.logger.feedback_warning(remark)
        return geom_thematic_result

    def _postprocess_returns_input(
        self,
        geom_preresult: BaseGeometry,
        geom_thematic: BaseGeometry,
        reference_union: BaseGeometry,
        mitre_limit: float,
        correction_distance: float,
    ) -> bool:
        """
        Whether `_postprocess_preresult` returns the input itself (a circle,
        or a pre-result equal to the input), without relevant geometries.
        Mirrors its checks; used to derive results without post-processing.
        """
        geom_preresult = _ring_as_line(geom_preresult)
        geom_thematic = ensure_valid(_ring_as_line(geom_thematic))
        if geom_thematic is None or geom_thematic.is_empty:
            return False
        if (
            geom_preresult is None
            or geom_preresult.is_empty
            or to_multi(geom_preresult).geom_type != to_multi(geom_thematic).geom_type
            or geom_preresult.geom_type
            in (
                "Point",
                "MultiPoint",
                "LineString",
                "MultiLineString",
                "GeometryCollection",
            )
        ):
            return False
        polygonal_reference_union = self._get_polygonal_reference_union_cached(
            reference_union
        )
        if (
            self.config.od_strategy == OpenDomainStrategy.EXCLUDE
            and not polygonal_reference_union.is_empty
        ):
            geom_preresult = safe_intersection(
                geom_preresult, polygonal_reference_union
            )
        if (
            get_shape_index(geom_thematic.area, geom_thematic.length)
            > self.config.threshold_circle_ratio
        ):
            return True
        return _EQUALITY_CACHE.equal(
            geom_preresult,
            geom_thematic,
            correction_distance=correction_distance,
            mitre_limit=mitre_limit,
        )

    def _create_virtual_reference(
        self,
        geometry: BaseGeometry,
        relevant_distance: float,
        reference_union: BaseGeometry,
        correction_distance: float,
        mitre_limit: float,
        use_outer_boundary: bool = False,
    ) -> BaseGeometry:
        """
        Creates a 'virtual reference polygon' for areas not covered by reference data.

        Useful for 'Onbekend Terrein' (Open Domain) strategies.

        Parameters
        ----------
        geometry : BaseGeometry
            The thematic geometry.
        relevant_distance : float
            Maximum alignment distance.
        reference_union : BaseGeometry
            The (local) union of the reference features near the geometry.
        correction_distance : float
            Small buffer for noise reduction.
        mitre_limit : float
            Mitre limit for buffering.
        use_outer_boundary : bool, optional
            If True, considers the outer boundary for the virtual polygon.

        Returns
        -------
        BaseGeometry
            The generated virtual reference geometry.
        """
        buffer_distance = relevant_distance / 2
        geom_thematic_buffered = ensure_valid(
            buffer_pos(
                geometry,
                (self.config.buffer_multiplication_factor * relevant_distance)
                + correction_distance,
                mitre_limit,
            )
        )
        clip_ref_thematic_buffered = safe_intersection(
            reference_union, geom_thematic_buffered
        )
        virtual_reference = safe_difference(
            geom_thematic_buffered, clip_ref_thematic_buffered
        )

        if use_outer_boundary:
            geom_1 = safe_difference(geometry, virtual_reference)
            geom_2 = buffer_neg_pos(geom_1, buffer_distance)
            geom_3 = safe_intersection(geom_2, geometry)
            virtual_reference = safe_unary_union([geom_3, virtual_reference])

        # Canonical part/vertex order (as in _od_snap): equidistant snap
        # candidates are then chosen independently of how the reference union
        # was composed (local vs. complete layer, GEOS version/platform).
        return normalize(virtual_reference)

    @staticmethod
    def _add_multi_polygons_from_geom_to_array(
        geom: BaseGeometry, array: List[BaseGeometry]
    ) -> List[BaseGeometry]:
        """
        Extracts polygons from a geometry and appends them to an array.

        Parameters
        ----------
        geom : BaseGeometry
            Input geometry (could be a GeometryCollection).
        array : List[BaseGeometry]
            Target list to append polygons to.

        Returns
        -------
        List[BaseGeometry]
            The updated list containing extracted polygons.
        """
        if geom is None or geom.is_empty:
            return array
        for g in get_parts(geom):
            if g is None or g.is_empty:
                continue
            g = ensure_valid(g)
            if str(g.geom_type) in ["Polygon", "MultiPolygon"]:
                array.append(g)
        return array

    @staticmethod
    def _calculate_inner_outer(
        input_geometry: BaseGeometry, relevant_distance: float, max_outer_buffer: int
    ) -> tuple:
        """
        Splits a polygon into inner and outer zones for optimized processing.

        Parameters
        ----------
        input_geometry : BaseGeometry
            The geometry to split.
        relevant_distance : float
            The distance used to define the 'outer' shell.
        max_outer_buffer : int
            Buffer size used to define the outer processing band around thematic geometry.

        Returns
        -------
        tuple
            A tuple of (inner_geometry, outer_geometry).
        """
        input_geometry = safe_unary_union(get_parts(input_geometry))
        input_geometry_inner = buffer_neg(input_geometry, relevant_distance)
        input_geometry_double_inner = buffer_neg(
            input_geometry, 2 * relevant_distance + max_outer_buffer
        )
        input_geometry_outer = safe_difference(
            input_geometry, input_geometry_double_inner
        )
        return input_geometry_inner, input_geometry_outer
