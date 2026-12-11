"""Dieussaert processor: overlay-based alignment of polygons."""

import threading
import time
from collections import OrderedDict
from typing import Any

from shapely import GeometryCollection
from shapely import MultiPolygon
from shapely import Polygon
from shapely import normalize
from shapely.geometry.base import BaseGeometry

from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessorID
from brdr.enums import SnapStrategy
from brdr.errors import BrdrConfigError
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry_utils import LocalClipper
from brdr.geometry_utils import buffer_neg
from brdr.geometry_utils import buffer_neg_pos
from brdr.geometry_utils import buffer_pos
from brdr.geometry_utils import ensure_valid
from brdr.geometry_utils import safe_difference
from brdr.geometry_utils import safe_intersection
from brdr.geometry_utils import safe_intersects
from brdr.geometry_utils import safe_unary_union
from brdr.geometry_utils import safe_union
from brdr.geometry_utils import snap_geometry_to_reference
from brdr.geometry_utils import to_multi
from brdr.processor.base import BaseProcessor
from brdr.processor.base import _context
from brdr.typings import InputId
from brdr.typings import ProcessResult
from brdr.typings import ReferenceContext
from brdr.utils.common import get_relevant_polygons_from_geom


class DieussaertGeometryProcessor(BaseProcessor):
    """
    Processor implementing the Dieussaert area-based alignment algorithm.

    Unlike vertex snapping, this processor evaluates the overlap between thematic
    geometries and reference polygons. It decides per reference feature whether
    to include it fully, partially, or exclude it based on area-based thresholds.

    Attributes
    ----------
    processor_id : ProcessorID
        The unique identifier for this processor (ProcessorID.DIEUSSAERT).
    """

    processor_id = ProcessorID.DIEUSSAERT

    def _validate_input(self, input_geometry: BaseGeometry) -> None:
        if not isinstance(input_geometry, (Polygon, MultiPolygon)):
            raise ValueError(
                "Dieussaert algorithm can only be used when input geometry is polygon or multipolygon."
            )

    # number of outer geometries (about: features being processed at the same
    # time) whose reference overlays are kept
    _OVERLAY_CACHE_SIZE = 64

    def _reference_overlay_cache(self, input_geometry_outer) -> dict:
        """
        The cache of reference overlays for this exact outer geometry: maps
        a reference id to [reference geometry, intersection, difference].
        Keyed on the WKB so that the same geometry, recomputed for another
        relevant distance, finds the entries again; bounded to the most
        recently used geometries.
        """
        key = input_geometry_outer.wkb
        with self._overlay_cache_lock:
            caches = self._overlay_caches
            cache = caches.get(key)
            if cache is None:
                cache = {}
                caches[key] = cache
                while len(caches) > self._OVERLAY_CACHE_SIZE:
                    caches.popitem(last=False)
            else:
                caches.move_to_end(key)
        return cache

    def __init__(self, config: ProcessorConfig, feedback: Any = None):
        super().__init__(config=config, feedback=feedback)
        self._overlay_caches = OrderedDict()
        self._overlay_cache_lock = threading.Lock()

    def __getstate__(self):
        # locks cannot be pickled or copied; the cache is rebuilt on demand
        state = self.__dict__.copy()
        state.pop("_overlay_cache_lock", None)
        state["_overlay_caches"] = OrderedDict()
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._overlay_cache_lock = threading.Lock()

    @staticmethod
    def _intersecting_reference_ids(reference_data, geometry):
        """The ids of the references intersecting `geometry` (a set), or False
        when the query fails. The tree query prepares a temporary copy, so
        `geometry` itself is never prepared."""
        try:
            hits = reference_data.tree.query(
                ensure_valid(geometry), predicate="intersects"
            )
        except Exception:
            return False
        return set(reference_data.items.take(hits).tolist())

    def uses_reference_elements(self, geometry: BaseGeometry) -> bool:
        return False

    def _splits_into_parts(self, geometry: BaseGeometry) -> bool:
        """True when `process` handles the parts of `geometry` one by one."""
        return (
            self.config.multi_as_single_modus
            and geometry is not None
            and not geometry.is_empty
            and len(to_multi(geometry).geoms) > 1
        )

    def _reference_work_zone(
        self, geometry: BaseGeometry, relevant_distance: float
    ) -> BaseGeometry:
        """
        The part of `geometry` where the reference union is used.

        The inner part of a geometry is kept as is, so apart from EXCLUDE (which
        also removes open domain inside the geometry) the reference union only
        matters near the outer band (see `_calculate_inner_outer`). For large
        geometries this keeps the local union small: only the reference
        features along the boundary instead of all features inside.
        """
        if self.config.od_strategy == OpenDomainStrategy.EXCLUDE:
            return geometry
        _, outer = self._calculate_inner_outer(
            geometry, relevant_distance, self.config.max_outer_buffer
        )
        return outer

    def preselect_reference_union(
        self, reference_data, geometry, max_relevant_distance, correction_distance
    ):
        if self._splits_into_parts(geometry):
            # Each part gets its own (small) local union in `process`.
            return None
        # The outer band for the largest relevant distance contains the band
        # of every smaller relevant distance.
        return self.local_reference_union(
            reference_data,
            self._reference_work_zone(geometry, max_relevant_distance),
            max_relevant_distance,
            correction_distance,
            self.config.buffer_multiplication_factor,
            predicate="intersects",
        )

    def _process_core(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        relevant_distance: float,
        mitre_limit: float,
        correction_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        Coordinates the alignment process for single or multi-geometries.

        If `multi_as_single_modus` is enabled (default), MultiPolygons are
        processed part by part and merged afterward.

        Parameters
        ----------
        input_geometry : BaseGeometry
            The thematic geometry to align.
        reference_data : AlignerFeatureCollection
            The reference (target) dataset.
        relevant_distance : float
            The distance threshold for alignment decisions.
        mitre_limit : float
            Mitre limit for buffering operations.
        correction_distance : float
            Distance used for noise and sliver removal.
        **kwargs : Any
            Additional processor arguments.

        Returns
        -------
        ProcessResult
            The merged or single result of the alignment process.

        Notes
        -----
        The algorithm optimizes performance by splitting the input into an
        'inner' and 'outer' zone. Only the 'outer' zone (near the boundaries)
        is evaluated against reference data.



        ```{mermaid}
        graph TD
            Start[Input Geometry] --> Split[Split: Inner vs Outer]
            Split --> Query[Spatial Query Reference Data]
            Query --> OD[Process Open Domain]
            Query --> Ref[Process Intersecting Refs]
            OD --> Combine[Combine Results]
            Ref --> Combine
            Combine --> Post[Post-processing]
            Post --> End[ProcessResult]
        ```
        """
        self.check_area_limit(input_geometry)
        perf_collector = kwargs.get("perf_collector")
        reference_context = _context(kwargs)
        reference_candidates = reference_context.candidates
        reference_union_candidates = reference_context.union
        if (
            not self.config.multi_as_single_modus
            or input_geometry is None
            or input_geometry.is_empty
            or len(to_multi(input_geometry).geoms) == 1
        ):
            return self._process(
                input_geometry=input_geometry,
                relevant_distance=relevant_distance,
                mitre_limit=mitre_limit,
                reference_data=reference_data,
                correction_distance=correction_distance,
                reference_candidates=reference_candidates,
                reference_union_candidates=reference_union_candidates,
                perf_collector=perf_collector,
            )
        else:
            input_geometry = to_multi(input_geometry)
            allowed = (
                None if reference_candidates is None else set(reference_candidates)
            )
            list_with_process_results = []
            for input_geom_single in input_geometry.geoms:
                # Per part only the references near that part: the candidates
                # and the union of the whole geometry would make every part pay
                # for the size of the whole geometry.
                part_candidates = self._nearby_reference_ids(
                    reference_data,
                    input_geom_single,
                    relevant_distance,
                    correction_distance,
                    self.config.buffer_multiplication_factor,
                ).tolist()
                if allowed is not None:
                    part_candidates = [k for k in part_candidates if k in allowed]
                process_result = self._process(
                    input_geometry=input_geom_single,
                    relevant_distance=relevant_distance,
                    mitre_limit=mitre_limit,
                    reference_data=reference_data,
                    correction_distance=correction_distance,
                    reference_candidates=part_candidates,
                    reference_union_candidates=None,
                    perf_collector=perf_collector,
                )
                list_with_process_results.append(process_result)
            return self._merge_process_results(list_with_process_results)

    def _merge_process_results(
        self, list_process_results: list[ProcessResult]
    ) -> ProcessResult:
        """
        Merges multiple ProcessResult objects into a single result.

        This is used when a MultiPolygon is processed as individual components.
        It performs a unary union on all geometric keys and aggregates remarks.

        Parameters
        ----------
        list_process_results : list[ProcessResult]
            List of individual results to merge.

        Returns
        -------
        ProcessResult
            A single aggregated ProcessResult.
        """
        if len(list_process_results) == 1:
            return list_process_results[0]

        merged_process_result = ProcessResult()
        geometries_by_key: dict[str, list[BaseGeometry]] = {}
        for process_result in list_process_results:
            for key in process_result:
                value = process_result[key]
                if key in ["metadata", "observations"]:
                    # This will add the needed keys to the processResult. The values are filled afterwards
                    if key in merged_process_result:
                        continue
                    else:
                        merged_process_result[key] = {}
                    continue
                if key == "properties":
                    if key in merged_process_result:
                        existing_remarks = merged_process_result[key][REMARK_FIELD_NAME]
                    else:
                        merged_process_result[key] = {}
                        existing_remarks = []

                    existing_remarks.extend(value[REMARK_FIELD_NAME])
                    merged_process_result[key][REMARK_FIELD_NAME] = existing_remarks
                    continue
                if isinstance(value, BaseGeometry):
                    geom = value
                    if geom is None:
                        geom = GeometryCollection()
                    geometries_by_key.setdefault(key, []).append(geom)
                else:
                    raise ValueError(
                        f"Invalid element with key {str(key)} for ProcessResult"
                    )

        for key, geoms in geometries_by_key.items():
            if len(geoms) == 0:
                merged_process_result[key] = GeometryCollection()
            elif len(geoms) == 1:
                merged_process_result[key] = geoms[0]
            else:
                merged_process_result[key] = safe_unary_union(geoms)

        return merged_process_result

    def _process(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        relevant_distance: float,
        mitre_limit: float,
        correction_distance: float,
        reference_candidates: list[InputId] | None = None,
        reference_union_candidates: BaseGeometry | None = None,
        perf_collector=None,
    ) -> ProcessResult:
        """
        Internal core logic for the Dieussaert algorithm on a single geometry.
        """
        t_total = time.perf_counter()

        # CALCULATE INNER and OUTER INPUT GEOMETRY for performance optimization on big geometries
        # combine all parts of the input geometry to one polygon
        input_geometry_inner, input_geometry_outer = self._calculate_inner_outer(
            input_geometry, relevant_distance, self.config.max_outer_buffer
        )
        # get a list of all ref_ids that are intersecting the thematic geometry; we take it bigger because we want to check if there are also reference geometries on a relevant distance.
        input_geometry_outer_buffered = buffer_pos(
            input_geometry_outer,
            relevant_distance * self.config.buffer_multiplication_factor,
        )
        t_query = time.perf_counter()
        ref_intersections = self._candidate_ids(
            ReferenceContext(candidates=reference_candidates),
            reference_data,
            input_geometry_outer_buffered,
        )
        if perf_collector is not None:
            perf_collector.add(
                "processor.dieussaert.reference_query",
                time.perf_counter() - t_query,
            )
        # Overlays of the outer geometry with each reference do not depend on
        # the relevant distance when the outer geometry is the same (usually
        # the case): reuse them between the calls for one feature.
        overlay_cache = self._reference_overlay_cache(input_geometry_outer)
        # The references intersecting the outer geometry, queried once when an
        # overlay is missing. Not with prep(): that prepares the geometry in
        # place, and it is shared with the threads of the other distances
        # (GEOS crashes on a geometry prepared while another thread uses it).
        intersecting_ids = None
        # Only the reference features near this geometry matter: a local union is
        # equivalent within the search area and much cheaper than operating on
        # the union of the complete reference layer.
        if reference_union_candidates is not None:
            reference_union = reference_union_candidates
        else:
            reference_union = self.local_reference_union(
                reference_data,
                (
                    input_geometry
                    if self.config.od_strategy == OpenDomainStrategy.EXCLUDE
                    else input_geometry_outer
                ),
                relevant_distance,
                correction_distance,
                self.config.buffer_multiplication_factor,
                predicate="intersects",
            )

        buffer_distance = relevant_distance / 2
        (
            preresult,
            relevant_intersection_array,
            relevant_diff_array,
        ) = self._calculate_intersection_between_geometry_and_od(
            input_geometry_outer,
            input_geometry_inner,
            relevant_distance,
            reference_union,
            mitre_limit,
            correction_distance,
        )

        t_intersections = time.perf_counter()
        # Large geometries: overlay each reference with the local piece of the
        # outer/inner geometry instead of the whole (identical result), which
        # keeps the loop linear instead of quadratic in the geometry size.
        outer_clipper = LocalClipper(input_geometry_outer)
        inner_clipper = LocalClipper(input_geometry_inner)
        for key_ref in ref_intersections:
            geom_reference = reference_data[key_ref].geometry
            if not isinstance(geom_reference, (Polygon, MultiPolygon)):
                raise BrdrConfigError(
                    "Dieussaert algorithm can only be used when all reference "
                    "geometries are polygons or multipolygons (reference "
                    f"{key_ref!r} is a {geom_reference.geom_type}). Use the "
                    "AlignerGeometryProcessor or NetworkGeometryProcessor for "
                    "linear or point references."
                )
            overlay = overlay_cache.get(key_ref)
            if overlay is None or overlay[0] is not geom_reference:
                overlay = [geom_reference, None, None]
                # Cheap boolean pre-check before expensive intersection construction
                if intersecting_ids is None:
                    intersecting_ids = self._intersecting_reference_ids(
                        reference_data, input_geometry_outer
                    )
                if intersecting_ids is not False:
                    intersects = key_ref in intersecting_ids
                else:
                    # Fallback for topology/runtime issues: robust but slower.
                    intersects = safe_intersects(input_geometry_outer, geom_reference)
                if intersects:
                    overlay[1] = safe_intersection(
                        outer_clipper.local(geom_reference), geom_reference
                    )
                overlay_cache[key_ref] = overlay
            geom_intersection = overlay[1]
            if geom_intersection is None or geom_intersection.is_empty:
                continue

            def _geom_difference(overlay=overlay):
                if overlay[2] is None:
                    overlay[2] = safe_difference(overlay[0], overlay[1])
                return overlay[2]

            (
                geom,
                relevant_intersection,
                relevant_diff,
            ) = self._calculate_geom_by_intersection_and_reference(
                geom_intersection=geom_intersection,
                geom_reference=geom_reference,
                input_geometry_inner=inner_clipper.local(geom_reference),
                is_open_domain=False,
                buffer_distance=buffer_distance,
                mitre_limit=mitre_limit,
                get_geom_difference=_geom_difference,
            )
            self._add_multi_polygons_from_geom_to_array(geom, preresult)
            self._add_multi_polygons_from_geom_to_array(
                relevant_intersection, relevant_intersection_array
            )
            self._add_multi_polygons_from_geom_to_array(
                relevant_diff, relevant_diff_array
            )
        if perf_collector is not None:
            perf_collector.add(
                "processor.dieussaert.reference_loop",
                time.perf_counter() - t_intersections,
            )

        if len(relevant_intersection_array) == 0:
            relevant_intersection = Polygon()
        elif len(relevant_intersection_array) == 1:
            relevant_intersection = relevant_intersection_array[0]
        else:
            relevant_intersection = safe_unary_union(relevant_intersection_array)

        if len(relevant_diff_array) == 0:
            relevant_diff = Polygon()
        elif len(relevant_diff_array) == 1:
            relevant_diff = relevant_diff_array[0]
        else:
            relevant_diff = safe_unary_union(relevant_diff_array)

        preresult.append(input_geometry_inner)
        if len(preresult) == 1:
            geom_preresult = preresult[0]
        else:
            geom_preresult = safe_unary_union(preresult)
        t_post = time.perf_counter()
        process_result = self._postprocess_preresult(
            geom_preresult,
            input_geometry,
            relevant_intersection,
            relevant_diff,
            relevant_distance,
            reference_union,
            mitre_limit,
            correction_distance,
        )
        if perf_collector is not None:
            perf_collector.add(
                "processor.dieussaert.postprocess",
                time.perf_counter() - t_post,
            )
            perf_collector.add(
                "processor.dieussaert.total", time.perf_counter() - t_total
            )
        return process_result

    def _od_snap(
        self, geometry, relevant_distance, snap_strategy, mitre_limit, reference_union
    ):
        # all OD-parts wil be added AS IS
        geom_thematic_od = safe_difference(geometry, reference_union)
        if geom_thematic_od is None or geom_thematic_od.is_empty:
            return geom_thematic_od
        geom_thematic_od = to_multi(geom_thematic_od, geomtype="Polygon")
        out = []
        for p in geom_thematic_od.geoms:
            reference = safe_intersection(
                reference_union,
                ensure_valid(
                    buffer_pos(
                        p,
                        self.config.buffer_multiplication_factor * relevant_distance,
                        mitre_limit=mitre_limit,
                    )
                ),
            )
            # Canonical part/vertex order: equidistant snap candidates are then
            # chosen independently of how the reference union was composed.
            reference = normalize(reference)
            p_snapped = snap_geometry_to_reference(
                p,
                reference,
                max_segment_length=self.config.partial_snap_max_segment_length,
                snap_strategy=snap_strategy,
                tolerance=relevant_distance,
                angle_threshold_degrees=self.config.angle_threshold_degrees,
            )
            out.append(p_snapped)
        return safe_unary_union(out)

    @staticmethod
    def _od_full_area(geometry, relevant_distance, reference_union, mitre_limit):
        buffer_distance = relevant_distance / 2
        geom_theme_od = safe_difference(geometry, reference_union)
        geom_theme_min_buffered = buffer_neg(
            buffer_pos(
                buffer_neg(
                    geometry,
                    relevant_distance,
                    mitre_limit=mitre_limit,
                ),
                buffer_distance,
                mitre_limit=mitre_limit,
            ),
            buffer_distance,
            mitre_limit=mitre_limit,
        )
        geom_theme_od_clipped_min_buffered = safe_intersection(
            geom_theme_min_buffered, geom_theme_od
        )
        geom_theme_od_min_clipped_plus_buffered = buffer_pos(
            geom_theme_od_clipped_min_buffered,
            relevant_distance,
            mitre_limit=mitre_limit,
        )
        geom_theme_od_min_clipped_plus_buffered_clipped = safe_intersection(
            geom_theme_od_min_clipped_plus_buffered, geom_theme_od
        )
        geom_thematic_od = geom_theme_od_min_clipped_plus_buffered_clipped
        return geom_thematic_od

    def _od_snap_all_side(
        self,
        geometry,
        input_geometry_inner,
        relevant_distance,
        correction_distance,
        mitre_limit,
        reference_union,
        outer=False,
    ):
        """
        Calculate open-domain geometry by snapping to a virtual reference on all sides.

        Parameters
        ----------
        geometry : BaseGeometry
            Input thematic geometry.
        input_geometry_inner : BaseGeometry
            Inner geometry used to constrain open-domain relevance.
        relevant_distance : float
            Maximum distance used for open-domain snapping logic.
        correction_distance : float
            Technical cleanup tolerance.
        mitre_limit : float
            Mitre limit used in buffer operations.
        reference_union : BaseGeometry
            Union of reference geometries.
        outer : bool, optional
            If True, include outer boundary behavior when building virtual reference.

        Returns
        -------
        tuple
            `(geom_thematic_od, relevant_difference_array, relevant_intersection_array)`.
        """
        buffer_distance = relevant_distance / 2
        relevant_difference_array = []
        relevant_intersection_array = []
        geom_reference = self._create_virtual_reference(
            geometry,
            relevant_distance,
            reference_union,
            correction_distance,
            mitre_limit,
            outer,
        )

        geom_thematic = geometry
        if geom_reference.is_empty or geom_reference is None:
            geom_thematic_od = geom_reference
        else:
            geom_intersection = safe_intersection(geom_reference, geom_thematic)
            # geom_intersection = safe_unary_union([geom_intersection])

            # calculate the geometry for the 'virtual' OD parcel
            (
                geom_thematic_od,
                geom_relevant_intersection,
                geom_relevant_diff,
            ) = self._calculate_geom_by_intersection_and_reference(
                geom_intersection=geom_intersection,
                geom_reference=geom_reference,
                input_geometry_inner=input_geometry_inner,
                is_open_domain=True,
                buffer_distance=buffer_distance,
                mitre_limit=mitre_limit,
            )

            relevant_intersection_array = self._add_multi_polygons_from_geom_to_array(
                geom_relevant_intersection, []
            )
            relevant_difference_array = self._add_multi_polygons_from_geom_to_array(
                geom_relevant_diff, []
            )
            # geom_thematic_od = safe_unary_union(geom_thematic_od_array)
        return geom_thematic_od, relevant_difference_array, relevant_intersection_array

    def _calculate_intersection_between_geometry_and_od(
        self,
        input_geometry,
        input_geometry_inner,
        relevant_distance,
        reference_union,
        mitre_limit,
        correction_distance,
    ):
        """
        Calculate intersections between thematic geometry and open-domain area.

        Parameters
        ----------
        input_geometry : BaseGeometry
            Input thematic geometry.
        input_geometry_inner : BaseGeometry
            Inner part of the thematic geometry.
        relevant_distance : float
            Maximum distance used for open-domain processing.
        reference_union : BaseGeometry
            Union of reference geometries.
        mitre_limit : float
            Mitre limit for buffer operations.
        correction_distance : float
            Technical cleanup tolerance.

        Returns
        -------
        tuple
            `(geom_thematic_od, relevant_difference_array, relevant_intersection_array)`.
        """
        # Calculate the intersection between thematic and Open Domain
        # buffer_distance = relevant_distance / 2
        relevant_intersection_array = []
        relevant_difference_array = []
        geom_thematic_od = Polygon()

        if self.config.od_strategy == OpenDomainStrategy.AS_IS:
            # All parts that are not covered by the reference layer are added to the
            #         resulting geometry AS IS
            self.logger.feedback_debug("OD-strategy AS IS")
            # all OD-parts wil be added AS IS
            geom_thematic_od = safe_difference(input_geometry, reference_union)

        elif (
            self.config.od_strategy == OpenDomainStrategy.SNAP_INNER_SIDE
            or self.config.od_strategy == OpenDomainStrategy.EXCLUDE
        ):
            # integrates the entire inner area of the input geometry,
            # so Open Domain of the inner area is included in the result
            self.logger.feedback_debug("OD-strategy OD_SNAP_INNER_SIDE or EXCLUDE")
            geom_thematic_od = self._od_full_area(
                input_geometry, relevant_distance, reference_union, mitre_limit
            )

        elif self.config.od_strategy == OpenDomainStrategy.SNAP_ALL_SIDE:
            #  Inner & Outer-reference-boundaries are used.
            # integrates the entire inner area of the input geometry,
            self.logger.feedback_debug("OD-strategy OD-SNAP_ALL_SIDE")
            (
                geom_thematic_od,
                relevant_difference_array,
                relevant_intersection_array,
            ) = self._od_snap_all_side(
                input_geometry,
                input_geometry_inner,
                relevant_distance,
                correction_distance,
                mitre_limit,
                reference_union,
                outer=False,
            )
            # This part calculates the full area
            geom_theme_od_min_clipped_plus_buffered_clipped = self._od_full_area(
                geometry=input_geometry,
                relevant_distance=relevant_distance,
                reference_union=reference_union,
                mitre_limit=mitre_limit,
            )
            # UNION of both elements
            geom_thematic_od = safe_union(
                geom_theme_od_min_clipped_plus_buffered_clipped, geom_thematic_od
            )
        elif self.config.od_strategy == OpenDomainStrategy.SNAP_PREFER_VERTICES:
            self.logger.feedback_debug("OD-strategy SNAP_PREFER_VERTICES")
            geom_thematic_od = self._od_snap(
                geometry=input_geometry,
                relevant_distance=relevant_distance,
                snap_strategy=SnapStrategy.PREFER_VERTICES,
                mitre_limit=mitre_limit,
                reference_union=reference_union,
            )
        elif self.config.od_strategy == OpenDomainStrategy.SNAP_PREFER_ENDS_AND_ANGLES:
            self.logger.feedback_debug("OD-strategy SNAP_PREFER_ENDS_AND_ANGLES")
            geom_thematic_od = self._od_snap(
                geometry=input_geometry,
                relevant_distance=relevant_distance,
                snap_strategy=SnapStrategy.PREFER_ENDS_AND_ANGLES,
                mitre_limit=mitre_limit,
                reference_union=reference_union,
            )

        elif self.config.od_strategy == OpenDomainStrategy.SNAP_NO_PREFERENCE:
            self.logger.feedback_debug("OD-strategy SNAP_NO_PREFERENCE")
            geom_thematic_od = self._od_snap(
                geometry=input_geometry,
                relevant_distance=relevant_distance,
                snap_strategy=SnapStrategy.NO_PREFERENCE,
                mitre_limit=mitre_limit,
                reference_union=reference_union,
            )

        elif self.config.od_strategy == OpenDomainStrategy.SNAP_ONLY_VERTICES:
            self.logger.feedback_debug("OD-strategy SNAP_ONLY_VERTICES")
            geom_thematic_od = self._od_snap(
                geometry=input_geometry,
                relevant_distance=relevant_distance,
                snap_strategy=SnapStrategy.ONLY_VERTICES,
                mitre_limit=mitre_limit,
                reference_union=reference_union,
            )

        # ADD THEMATIC_OD
        preresult = self._add_multi_polygons_from_geom_to_array(geom_thematic_od, [])
        return (
            preresult,
            relevant_intersection_array,
            relevant_difference_array,
        )

    def _calculate_geom_by_intersection_and_reference(
        self,
        *,
        geom_intersection: BaseGeometry,
        geom_reference: BaseGeometry,
        input_geometry_inner: BaseGeometry,
        is_open_domain: bool,
        buffer_distance: float,
        mitre_limit: float,
        get_geom_difference=None,
    ) -> tuple[BaseGeometry, BaseGeometry, BaseGeometry]:
        """
        Decides the resulting geometry for a specific intersection area.

        This is the heart of the area-based decision logic. It calculates the
        percentage of overlap and applies thresholds for inclusion/exclusion.

        Parameters
        ----------
        geom_intersection : BaseGeometry
            The intersection between input and reference.
        geom_reference : BaseGeometry
            The specific reference feature being evaluated.
        input_geometry_inner : BaseGeometry
            The protected inner part of the input.
        is_open_domain : bool
            Whether this calculation is for an area without reference features.
        buffer_distance : float
            Buffer used to define "relevance".
        mitre_limit : float
            Mitre limit for buffering.
        get_geom_difference : callable, optional
            Returns ``geom_reference - geom_intersection`` (possibly cached);
            computed here when not given.

        Returns
        -------
        tuple
            A tuple containing (result_geometry, relevant_intersection, relevant_difference).

        Notes
        -----
        Overlap criteria:
        -   **Full Inclusion**: Overlap >= `threshold_inclusion_percentage`.
        -   **Full Exclusion**: Overlap < `threshold_exclusion_percentage`.
        -   **Partial Alignment**: Calculated via negative/positive buffering
            when overlap falls between thresholds.


        """

        def _empty_polygon() -> Polygon:
            # Keep return type stable for downstream union/array logic.
            return Polygon()

        buffer_distance_x2 = 2 * buffer_distance
        is_open_domain_reference = geom_reference.area == 0
        if is_open_domain_reference:
            overlap = float("inf")
        else:
            overlap = geom_intersection.area * 100 / geom_reference.area

        if (
            overlap < self.config.threshold_exclusion_percentage
            or geom_intersection.area < self.config.threshold_exclusion_area
        ):
            empty = _empty_polygon()
            return empty, empty, empty

        if (
            overlap >= self.config.threshold_inclusion_percentage
            and not is_open_domain_reference
        ):
            return geom_reference, geom_reference, _empty_polygon()

        if get_geom_difference is not None:
            geom_difference = get_geom_difference()
        else:
            geom_difference = safe_difference(geom_reference, geom_intersection)
        geom_relevant_intersection = buffer_neg(
            geom_intersection,
            buffer_distance,
            mitre_limit=mitre_limit,
        )
        geom_intersection_inner = safe_intersection(
            geom_intersection, input_geometry_inner
        )  # this part is the intersection-part that always has to be kept, because it is inside the inner_geometry

        geom_relevant_difference = buffer_neg(
            geom_difference,
            buffer_distance,
            mitre_limit=mitre_limit,
        )
        geom_difference_2_buffered = None

        def _get_geom_difference_2_buffered():
            nonlocal geom_difference_2_buffered
            if geom_difference_2_buffered is None:
                geom_intersection_buffered = buffer_pos(
                    geom_intersection, buffer_distance_x2
                )
                geom_difference_2 = safe_difference(
                    geom_reference, geom_intersection_buffered
                )
                geom_difference_2_buffered = buffer_pos(
                    geom_difference_2, buffer_distance_x2
                )
            return geom_difference_2_buffered

        if (
            not geom_intersection_inner.is_empty
            and geom_relevant_intersection.is_empty
            and not geom_relevant_difference.is_empty
        ):
            geom_x = safe_intersection(
                geom_intersection,
                buffer_pos(geom_intersection_inner, buffer_distance_x2),
            )

            geom_x = snap_geometry_to_reference(
                geom_x,
                geom_reference,
                max_segment_length=self.config.partial_snap_max_segment_length,
                snap_strategy=self.config.partial_snap_strategy,
                tolerance=2 * buffer_distance,
                angle_threshold_degrees=self.config.angle_threshold_degrees,
            )

            geom = geom_x
        elif (
            not geom_relevant_intersection.is_empty
            and not geom_relevant_difference.is_empty
        ):
            # relevant intersection and relevant difference

            # buffer_neg_pos(geom_difference) = buffer_pos of its negative
            # buffer, which is geom_relevant_difference: reuse it.
            geom_x = safe_difference(
                geom_reference,
                safe_intersection(
                    geom_difference,
                    buffer_pos(
                        geom_relevant_difference,
                        buffer_distance,
                        mitre_limit=mitre_limit,
                    ),
                ),
            )
            geom_x = buffer_neg_pos(geom_x, buffer_distance, mitre_limit=mitre_limit)
            geom_x = safe_difference(geom_x, _get_geom_difference_2_buffered())

            geom_x = safe_intersection(geom_x, geom_reference)

            if self.config.partial_snapping:
                geom_x = snap_geometry_to_reference(
                    geom_x,
                    geom_reference,
                    max_segment_length=self.config.partial_snap_max_segment_length,
                    snap_strategy=self.config.partial_snap_strategy,
                    tolerance=2 * buffer_distance,
                    angle_threshold_degrees=self.config.angle_threshold_degrees,
                )
            geom = safe_unary_union(
                [geom_x, geom_relevant_intersection, geom_intersection_inner]
            )

            # when calculating for OD, we create a 'virtual parcel'. When calculating this
            # virtual parcel, it is buffered to take outer boundaries into account.
            # This results in a side effect that there are extra non-logical parts included
            # in the result. The function below tries to exclude these non-logical parts.
            # see eo_id 206363 with relevant distance=0.2m and SNAP_ALL_SIDE
            if is_open_domain:
                geom = get_relevant_polygons_from_geom(
                    geom, buffer_distance, mitre_limit
                )
        elif (
            not geom_relevant_intersection.is_empty
            and geom_relevant_difference.is_empty
        ):
            geom = geom_reference
        elif (
            geom_relevant_intersection.is_empty
            and not geom_relevant_difference.is_empty
        ):
            geom = geom_relevant_intersection  # (=empty geometry)
        else:
            # No relevant intersection and no relevant difference
            if is_open_domain:
                # geom = geom_relevant_intersection  # (=empty geometry)
                geom = snap_geometry_to_reference(
                    geom_intersection,
                    geom_reference,
                    snap_strategy=self.config.partial_snap_strategy,
                    tolerance=2 * buffer_distance,
                    max_segment_length=self.config.partial_snap_max_segment_length,
                    angle_threshold_degrees=self.config.angle_threshold_degrees,
                )
            elif not geom_intersection_inner.is_empty:
                geom = safe_difference(
                    geom_reference, _get_geom_difference_2_buffered()
                )
            elif self.config.threshold_overlap_percentage < 0:
                # if we take a value of -1, the original border will be used
                geom = geom_intersection
            elif overlap > self.config.threshold_overlap_percentage:
                geom = geom_reference
            else:
                geom = geom_relevant_intersection  # (=empty geometry)
        return geom, geom_relevant_intersection, geom_relevant_difference
