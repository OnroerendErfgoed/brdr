"""Snap processor: snaps vertices to the reference."""

import time
from typing import Any

from shapely import GeometryCollection
from shapely import Polygon
from shapely.geometry.base import BaseGeometry

from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessorID
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry.operations import buffer_pos
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.snap import snap_geometry_to_reference
from brdr.processor.base import BaseProcessor
from brdr.processor.base import _context
from brdr.typings import ProcessResult


class SnapGeometryProcessor(BaseProcessor):
    """
    Processor that aligns geometries by snapping them to the reference data.

    This processor uses the snapping algorithm to pull the vertices of the
    thematic geometry towards the nearest components of the reference data
    within a specified distance.

    Attributes
    ----------
    processor_id : ProcessorID
        The unique identifier for this processor (ProcessorID.SNAP).
    """

    processor_id = ProcessorID.SNAP

    def uses_reference_elements(self, geometry: BaseGeometry) -> bool:
        return False

    def preselect_reference_union(
        self, reference_data, geometry, max_relevant_distance, correction_distance
    ):
        return self.local_polygonal_reference_union(
            reference_data,
            geometry,
            max_relevant_distance,
            correction_distance,
            self.config.buffer_multiplication_factor,
        )

    def _process_core(
        self,
        *,
        correction_distance: float,
        reference_data: AlignerFeatureCollection,
        input_geometry: BaseGeometry,
        mitre_limit: float,
        relevant_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        Aligns the input geometry by snapping its vertices to the reference geometries.

        The process considers the Open Domain (OD) strategy to determine how
        areas not covered by reference features should be handled (e.g.,
        ignored, kept as-is, or used as a virtual snapping target).
        Open-domain strategy effects are applied when polygonal reference
        coverage is present.

        Parameters
        ----------
        correction_distance : float
            Distance used for cleaning geometric noise.
        reference_data : AlignerFeatureCollection
            The collection of reference geometries.
        input_geometry : BaseGeometry
            The thematic geometry to be snapped.
        mitre_limit : float
            Mitre limit for buffering operations.
        relevant_distance : float
            The maximum distance within which snapping occurs.
        **kwargs : Any
            Additional arguments passed to the processor. Of the
            ``reference_context`` only the union is used: the snap targets are
            always queried for this relevant distance, because the result
            depends on the set of targets and may not depend on the other
            distances in the same run (the preselection is made for the
            largest one).

        Returns
        -------
        ProcessResult
            A dictionary containing the snapped result and difference metrics.

        Notes
        -----
        The snapping logic is influenced by the `od_strategy` (Open Domain):



        ```{mermaid}
        graph TD
            In[Input Geometry] --> OD{OD Strategy?}
            OD --> Poly{Polygonal ref coverage?}
            Poly -- No --> Snap[Snap to Real Refs]
            Poly -- Yes --> OD2{OD Strategy?}
            OD2 -- EXCLUDE --> Snap
            OD2 -- AS_IS --> Keep[Keep OD part as-is]
            OD2 -- OTHER --> Virtual[Create Virtual Ref]
            Virtual --> SnapAll[Snap to Real + Virtual Refs]
            Keep --> Merge[Merge snapped & as-is parts]
            Snap --> Post[Post-process Result]
            SnapAll --> Post
            Merge --> Post
        ```
        """
        perf_collector = kwargs.get("perf_collector")
        t_total = time.perf_counter()
        self.check_area_limit(input_geometry)
        snapped = []
        virtual_reference = Polygon()
        snap_strategy = self.config.snap_strategy
        # Local equivalent of the polygonal union of the complete reference layer.
        polygonal_reference_union = self.local_polygonal_reference_union(
            reference_data,
            input_geometry,
            relevant_distance,
            correction_distance,
            self.config.buffer_multiplication_factor,
            reference_union=_context(kwargs).union,
        )
        has_polygonal_od = not polygonal_reference_union.is_empty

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
        # Deliberately not `reference_candidates`, see the docstring.
        ref_intersections = reference_data.items.take(
            reference_data.tree.query(input_geometry_outer_buffered)
        ).tolist()
        if perf_collector is not None:
            perf_collector.add(
                "processor.snap.reference_query",
                time.perf_counter() - t_query,
            )

        ref_intersections_geoms = []
        for key_ref in ref_intersections:
            ref_geom = reference_data[key_ref].geometry
            ref_intersections_geoms.append(ref_geom)

        # Handle Open Domain (OD)logic
        if has_polygonal_od and self.config.od_strategy != OpenDomainStrategy.EXCLUDE:
            virtual_reference = self._create_virtual_reference(
                input_geometry,
                relevant_distance,
                polygonal_reference_union,
                correction_distance,
                mitre_limit,
                False,
            )

        if (
            self.config.od_strategy == OpenDomainStrategy.EXCLUDE
            or not has_polygonal_od
        ):
            pass
        elif self.config.od_strategy == OpenDomainStrategy.AS_IS:
            # Intersection with virtual reference is kept as original (no snapping)
            geom_od = safe_intersection(input_geometry, virtual_reference)
            snapped.append(geom_od)
        else:
            # Virtual reference is added to the list of snap targets
            ref_intersections_geoms.append(virtual_reference)

        # Execute the core snapping algorithm
        t_snap = time.perf_counter()
        ref_geometrycollection = GeometryCollection(ref_intersections_geoms)
        snapped_geom = snap_geometry_to_reference(
            input_geometry,
            ref_geometrycollection,
            snap_strategy=snap_strategy,
            max_segment_length=self.config.snap_max_segment_length,
            tolerance=relevant_distance,
            angle_threshold_degrees=self.config.angle_threshold_degrees,
            correction_distance=correction_distance,
        )
        snapped.append(snapped_geom)
        if perf_collector is not None:
            perf_collector.add("processor.snap.core", time.perf_counter() - t_snap)

        # Merge parts and clean the result
        geom_preresult = safe_unary_union(snapped)

        t_post = time.perf_counter()
        result_dict = self._postprocess_preresult(
            geom_preresult,
            input_geometry,
            GeometryCollection(),  # Relevant intersection is handled internally by snap
            GeometryCollection(),  # Relevant diff is handled internally by snap
            relevant_distance,
            polygonal_reference_union,
            mitre_limit,
            correction_distance,
        )
        if perf_collector is not None:
            perf_collector.add(
                "processor.snap.postprocess", time.perf_counter() - t_post
            )
            perf_collector.add("processor.snap.total", time.perf_counter() - t_total)

        return result_dict
