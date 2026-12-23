"""The `DieussaertGeometryProcessor` class: setup, caches and `_process_core`."""

import threading
import time
from collections import OrderedDict
from typing import Any

from shapely import GeometryCollection
from shapely import MultiPolygon
from shapely import Polygon
from shapely.geometry.base import BaseGeometry

from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessorID
from brdr.errors import BrdrReferenceTypeError
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry.normalize import LocalClipper
from brdr.geometry.operations import buffer_pos
from brdr.geometry.validity import ensure_valid
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_intersects
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.convert import to_multi
from brdr.processor.base import BaseProcessor
from brdr.processor.base import _context
from brdr.typings import InputId
from brdr.typings import ProcessResult
from brdr.typings import ReferenceContext
from brdr.utils.common import union_process_result
from brdr.processor.dieussaert.planning import PlanningMixin
from brdr.processor.dieussaert.reference import ReferenceCoreMixin
from brdr.processor.dieussaert.open_domain import OpenDomainMixin


class DieussaertGeometryProcessor(
    PlanningMixin, ReferenceCoreMixin, OpenDomainMixin, BaseProcessor
):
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

    # number of (reference, relevant distance) cores kept
    _CORE_CACHE_SIZE = 4096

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
        self._core_cache = OrderedDict()
        self._overlay_cache_lock = threading.Lock()

    def __getstate__(self):
        # locks cannot be pickled or copied; the caches are rebuilt on demand
        state = self.__dict__.copy()
        state.pop("_overlay_cache_lock", None)
        state["_overlay_caches"] = OrderedDict()
        state["_core_cache"] = OrderedDict()
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._core_cache = OrderedDict()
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
        relevant_only = kwargs.get("_relevant_only", False)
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
                relevant_only=relevant_only,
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
                    relevant_only=relevant_only,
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
        relevant_only: bool = False,
    ) -> ProcessResult:
        """
        Internal core logic for the Dieussaert algorithm on a single geometry.

        With `relevant_only` only the relevant intersection and difference
        are returned (no post-processing): see `derive_process_result`.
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
                raise BrdrReferenceTypeError(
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
            geom = self._keep_input_far_from_reference_borders(
                geom=geom,
                geom_intersection=geom_intersection,
                geom_reference=geom_reference,
                key_ref=key_ref,
                reference_data=reference_data,
                relevant_distance=relevant_distance,
                correction_distance=correction_distance,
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

        if relevant_only:
            preresult.append(input_geometry_inner)
            geom_preresult = (
                preresult[0] if len(preresult) == 1 else safe_unary_union(preresult)
            )
            if self._postprocess_returns_input(
                geom_preresult,
                input_geometry,
                reference_union,
                mitre_limit,
                correction_distance,
            ):
                relevant_intersection = GeometryCollection()
                relevant_diff = GeometryCollection()
            return union_process_result(
                {
                    "result_relevant_intersection": relevant_intersection,
                    "result_relevant_diff": relevant_diff,
                    "properties": {REMARK_FIELD_NAME: []},
                }
            )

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
