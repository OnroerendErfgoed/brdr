"""Reference side of the Dieussaert processor: work zone and reference core."""

import shapely
from shapely.geometry.base import BaseGeometry

from brdr.enums import OpenDomainStrategy
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry.operations import buffer_neg
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_symmetric_difference
from brdr.geometry.operations import safe_union
from brdr.typings import InputId


class ReferenceCoreMixin:
    """Reference work zone and reference core of `DieussaertGeometryProcessor`."""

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

    def _reference_core(
        self,
        geom_reference: BaseGeometry,
        key_ref: InputId,
        reference_data: AlignerFeatureCollection,
        relevant_distance: float,
    ) -> BaseGeometry:
        """
        The part of a reference polygon farther than `relevant_distance` from
        every reference border: its own border and, for overlapping reference
        layers, the borders of the other references inside it. Cached: a
        reference is shared by the thematic features around it.
        """
        key = (key_ref, relevant_distance)
        with self._overlay_cache_lock:
            cached = self._core_cache.get(key)
            if cached is not None and cached[0] is geom_reference:
                self._core_cache.move_to_end(key)
                return cached[1]
        core = self._compute_reference_core(
            geom_reference, key_ref, reference_data, relevant_distance
        )
        with self._overlay_cache_lock:
            self._core_cache[key] = (geom_reference, core)
            while len(self._core_cache) > self._CORE_CACHE_SIZE:
                self._core_cache.popitem(last=False)
        return core

    @staticmethod
    def _compute_reference_core(
        geom_reference, key_ref, reference_data, relevant_distance
    ) -> BaseGeometry:
        core = shapely.buffer(geom_reference, -relevant_distance)
        if core.is_empty:
            return core
        hits = reference_data.tree.query(core, predicate="intersects")
        others = [
            geometry
            for key, geometry in zip(
                reference_data.items.take(hits).tolist(),
                reference_data.tree.geometries.take(hits),
            )
            if key != key_ref
        ]
        if others:
            borders = shapely.union_all(shapely.boundary(others))
            core = safe_difference(core, shapely.buffer(borders, relevant_distance))
        return core

    def _keep_input_far_from_reference_borders(
        self,
        *,
        geom: BaseGeometry,
        geom_intersection: BaseGeometry,
        geom_reference: BaseGeometry,
        key_ref: InputId,
        reference_data: AlignerFeatureCollection,
        relevant_distance: float,
        correction_distance: float,
    ) -> BaseGeometry:
        """
        The result `geom` for one reference, with the input restored where it
        lies farther than `relevant_distance` from every reference border.

        There is no reference border to align to there, so the input border
        is kept. Without this, the buffers of the partial decision (and the
        full inclusion or exclusion of a reference) move thematic borders deep
        inside a reference polygon, e.g. cutting or filling sharp notches
        (issue #292). Differences narrower than `correction_distance` are
        left to the post-processing.
        """
        if relevant_distance <= 0 or geom is geom_intersection:
            return geom
        core = self._reference_core(
            geom_reference, key_ref, reference_data, relevant_distance
        )
        if core.is_empty:
            return geom
        input_far = safe_intersection(geom_intersection, core)
        if geom is None or geom.is_empty:
            changed_far = input_far
        else:
            changed_far = safe_symmetric_difference(
                safe_intersection(geom, core), input_far
            )
        if (
            changed_far is None
            or buffer_neg(changed_far, correction_distance / 2).is_empty
        ):
            return geom
        return safe_union(safe_difference(geom, core), input_far)
