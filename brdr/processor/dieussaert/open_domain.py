"""Open-domain side of the Dieussaert processor: snapping the open domain."""

from shapely import Polygon
from shapely import normalize
from shapely.geometry.base import BaseGeometry

from brdr.enums import OpenDomainStrategy
from brdr.enums import SnapStrategy
from brdr.geometry.operations import buffer_neg
from brdr.geometry.operations import buffer_neg_pos
from brdr.geometry.operations import buffer_pos
from brdr.geometry.validity import ensure_valid
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.operations import safe_union
from brdr.geometry.snap import snap_geometry_to_reference
from brdr.geometry.convert import to_multi
from brdr.utils.common import get_relevant_polygons_from_geom


class OpenDomainMixin:
    """Open-domain handling, mixed into `DieussaertGeometryProcessor`."""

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
