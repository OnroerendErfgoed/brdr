"""Planning side of the Dieussaert processor: distance groups and signatures."""

import copy
from typing import Any

import numpy as np
import shapely
from shapely import GeometryCollection
from shapely import MultiPolygon
from shapely import Polygon
from shapely.geometry.base import BaseGeometry

from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessRemark
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry.operations import buffer_neg
from brdr.geometry.operations import buffer_pos
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.convert import to_multi
from brdr.processor.base import RELEVANT_RESULT_KEYS
from brdr.typings import ProcessResult

# Open-domain strategies that snap the open domain to the reference vertices
# up to the relevant distance: not planned (`plan_distance_groups`).
_SNAPPING_OD_STRATEGIES = frozenset(
    {
        OpenDomainStrategy.SNAP_PREFER_VERTICES,
        OpenDomainStrategy.SNAP_PREFER_ENDS_AND_ANGLES,
        OpenDomainStrategy.SNAP_NO_PREFERENCE,
        OpenDomainStrategy.SNAP_ONLY_VERTICES,
    }
)


class PlanningMixin:
    """Distance-group planning, mixed into `DieussaertGeometryProcessor`."""

    def plan_distance_groups(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        relevant_distances: list[float],
        mitre_limit: float,
        correction_distance: float,
    ) -> list[list[float]] | None:
        """
        Groups of consecutive relevant distances with the same result.

        The result only changes where a reference polygon changes decision
        (fully in, out, or followed partially). Per reference that decision
        depends on whether the negative buffers of its intersection and
        difference with the thematic geometry are empty: tested here for
        every distance, much cheaper than processing it. Distances where
        every decision is fixed (no partial reference, no relevant open
        domain) and equal to the previous distance join its group.

        Returns None when nothing can be reused: then every distance is
        processed.
        """
        if not isinstance(input_geometry, (Polygon, MultiPolygon)):
            return None
        if self.config.od_strategy in _SNAPPING_OD_STRATEGIES:
            # Even a sliver of open domain between two references (numerical
            # noise) is snapped to reference vertices up to the relevant
            # distance, so the result can change with every distance.
            return None
        if self._splits_into_parts(input_geometry):
            parts = list(to_multi(input_geometry).geoms)
        else:
            parts = [safe_unary_union(shapely.get_parts(input_geometry))]
        signatures = []
        for part in parts:
            part_signatures = self._distance_signatures(
                part,
                reference_data,
                relevant_distances,
                mitre_limit,
                correction_distance,
            )
            if part_signatures is None:
                return None
            signatures.append(part_signatures)
        groups: list[list[float]] = []
        previous = None
        for i, rd in enumerate(relevant_distances):
            signature = tuple(s[i] for s in signatures)
            if any(s is None for s in signature):
                signature = None
            if signature is not None and signature == previous:
                groups[-1].append(rd)
            else:
                groups.append([rd])
            previous = signature
        if len(groups) == len(relevant_distances):
            return None
        return groups

    def _distance_signatures(
        self,
        geometry,
        reference_data,
        relevant_distances,
        mitre_limit,
        correction_distance,
    ) -> list | None:
        """
        Per relevant distance the decisions for the references of one
        (single) geometry, as in `_calculate_geom_by_intersection_and_reference`,
        or None for a distance where the result is not fixed by them.
        Returns None when the geometry cannot be planned at all.
        """
        config = self.config
        # A geometry thicker than the outer band is processed as a band that
        # depends on the distance (`_calculate_inner_outer`): not planned.
        if not buffer_neg(geometry, config.max_outer_buffer).is_empty:
            return None
        hits = reference_data.tree.query(geometry, predicate="intersects")
        references = reference_data.tree.geometries.take(hits)
        if len(references) == 0:
            return None
        if not np.isin(shapely.get_type_id(references), (3, 6)).all():
            return None  # non-polygon references: another processor decides
        reference_areas = shapely.area(references)
        if (reference_areas <= 0).any():
            return None
        intersections = shapely.intersection(geometry, references)
        intersection_areas = shapely.area(intersections)
        overlap = intersection_areas * 100 / reference_areas
        excluded = (overlap < config.threshold_exclusion_percentage) | (
            intersection_areas < config.threshold_exclusion_area
        )
        fully_in = ~excluded & (overlap >= config.threshold_inclusion_percentage)
        # Zero-area intersections (touching references) are always excluded.
        variable = ~excluded & ~fully_in & (intersection_areas > 0)
        intersections = intersections[variable]
        overlap = overlap[variable]
        differences = shapely.difference(references[variable], intersections)

        open_domain = safe_difference(geometry, shapely.union_all(references))
        has_open_domain = open_domain is not None and not open_domain.is_empty
        snap_all_side = config.od_strategy == OpenDomainStrategy.SNAP_ALL_SIDE
        if snap_all_side:
            # The open domain around the geometry is a virtual reference
            # (`_od_snap_all_side`): the references near it are needed.
            near = reference_data.tree.query(
                buffer_pos(
                    geometry,
                    max(relevant_distances) * config.buffer_multiplication_factor
                    + correction_distance,
                    mitre_limit=mitre_limit,
                ),
                predicate="intersects",
            )
            near_union = shapely.union_all(reference_data.tree.geometries.take(near))

        threshold = config.threshold_overlap_percentage
        signatures = []
        for rd in relevant_distances:
            if rd <= 0:
                signatures.append(None)
                continue
            buffer_distance = rd / 2
            if (
                has_open_domain
                and not buffer_neg(
                    open_domain, buffer_distance, mitre_limit=mitre_limit
                ).is_empty
            ):
                signatures.append(None)  # relevant open domain
                continue
            no_intersection = shapely.is_empty(
                shapely.buffer(
                    intersections,
                    -buffer_distance,
                    join_style="mitre",
                    mitre_limit=mitre_limit,
                )
            )
            no_difference = shapely.is_empty(
                shapely.buffer(
                    differences,
                    -buffer_distance,
                    join_style="mitre",
                    mitre_limit=mitre_limit,
                )
            )
            # as `_calculate_inner_outer` (default mitre limit)
            inner = buffer_neg(geometry, rd)
            in_inner = shapely.intersects(intersections, inner)
            partial = (
                (in_inner & no_intersection & ~no_difference)
                | (~no_intersection & ~no_difference)
                | (no_intersection & no_difference & in_inner)
            )
            if partial.any():
                signatures.append(None)
                continue
            if snap_all_side and not self._virtual_reference_excluded(
                geometry, inner, rd, near_union, mitre_limit, correction_distance
            ):
                signatures.append(None)
                continue
            # 0: excluded, 1: the reference, 2: the intersection
            both_empty = no_intersection & no_difference
            if threshold < 0:
                both_empty_code = np.full(len(overlap), 2)
            else:
                both_empty_code = np.where(overlap > threshold, 1, 0)
            codes = np.where(
                both_empty, both_empty_code, np.where(~no_intersection, 1, 0)
            )
            if self._changes_far_from_borders(
                references[variable],
                intersections,
                differences,
                codes,
                rd,
                correction_distance,
            ):
                # The input is restored deep inside a reference
                # (`_keep_input_far_from_reference_borders`): that part of
                # the result depends on the distance.
                signatures.append(None)
                continue
            signatures.append(tuple(codes.tolist()))
        return signatures

    @staticmethod
    def _changes_far_from_borders(
        references, intersections, differences, codes, relevant_distance, cd
    ) -> bool:
        """
        Whether a decision (0: excluded, 1: the reference) changes the input
        farther than `relevant_distance` from the border of its reference.
        Conservative: the borders of other (overlapping) references are not
        taken into account, so this may answer True needlessly, never False
        wrongly.
        """
        changed = np.where(codes == 0, intersections, differences)
        selected = (codes != 2) & ~shapely.is_empty(changed)
        if not selected.any():
            return False
        try:
            cores = shapely.buffer(references[selected], -relevant_distance)
            far = shapely.intersection(changed[selected], cores)
            return not shapely.is_empty(
                shapely.buffer(far, -cd / 2, join_style="mitre")
            ).all()
        except shapely.errors.GEOSException:
            return True  # not planned: every distance is processed

    def _virtual_reference_excluded(
        self,
        geometry,
        inner,
        relevant_distance,
        reference_union,
        mitre_limit,
        correction_distance,
    ) -> bool:
        """
        Whether the virtual reference of `_od_snap_all_side` (the open domain
        around the geometry) adds nothing that depends on the distance: it is
        excluded, as `_calculate_geom_by_intersection_and_reference` decides
        for an open-domain reference.
        """
        virtual = self._create_virtual_reference(
            geometry,
            relevant_distance,
            reference_union,
            correction_distance,
            mitre_limit,
            False,
        )
        if virtual is None or virtual.is_empty:
            return True
        intersection = safe_intersection(virtual, geometry)
        if intersection is None or intersection.is_empty:
            return True
        buffer_distance = relevant_distance / 2
        if not buffer_neg(
            intersection, buffer_distance, mitre_limit=mitre_limit
        ).is_empty:
            return False  # relevant intersection: (part of) the virtual reference
        if not safe_intersection(intersection, inner).is_empty:
            return False  # partial or snapped
        difference = safe_difference(virtual, intersection)
        # relevant difference only: excluded; otherwise snapped to it
        return not buffer_neg(
            difference, buffer_distance, mitre_limit=mitre_limit
        ).is_empty

    def derive_process_result(
        self,
        base_result: ProcessResult,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        relevant_distance: float,
        mitre_limit: float,
        correction_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        The result for `relevant_distance` from the result of another
        distance in the same group (`plan_distance_groups`): the same
        geometries, with the relevant intersection and difference computed
        for this distance (without the post-processing).
        """
        remarks = (base_result.get("properties") or {}).get(REMARK_FIELD_NAME) or []
        if not self._splits_into_parts(input_geometry) and any(
            remark in (ProcessRemark.RESULT_UNCHANGED, ProcessRemark.INPUT_CIRCLE)
            for remark in remarks
        ):
            # The post-processing returned the input itself, without relevant
            # geometries: it does so for every distance of the group (checked
            # per part in `_process` for a geometry processed part by part).
            relevant = {}
        else:
            relevant = self._process_core(
                input_geometry=input_geometry,
                reference_data=reference_data,
                relevant_distance=relevant_distance,
                mitre_limit=mitre_limit,
                correction_distance=correction_distance,
                _relevant_only=True,
                **kwargs,
            )
        result = ProcessResult()
        for key, value in base_result.items():
            if key in RELEVANT_RESULT_KEYS:
                continue
            # geometries are immutable; dicts (properties, ...) are copied
            result[key] = (
                value if isinstance(value, BaseGeometry) else copy.deepcopy(value)
            )
        for key in RELEVANT_RESULT_KEYS:
            result[key] = relevant.get(key, GeometryCollection())
        return result
