"""Reference-data side of `BaseProcessor`: context, local unions, candidate ids."""

from shapely import GeometryCollection
from shapely import MultiPolygon
from shapely import Polygon
from shapely import get_parts
from shapely.geometry.base import BaseGeometry

from brdr.geometry.operations import buffer_pos
from brdr.geometry.shapes import extract_points_lines_from_geometry
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_unary_union
from brdr.graph.edges import _build_reference_segment_index
from brdr.typings import NO_REFERENCE_CONTEXT
from brdr.typings import ReferenceContext


class ReferenceMixin:
    """Reference selection and local reference unions, mixed into `BaseProcessor`."""

    def build_reference_context(
        self,
        reference_data,
        geometry: BaseGeometry,
        max_relevant_distance: float,
        correction_distance: float,
        mitre_limit: float,
    ) -> ReferenceContext:
        """
        Preselect the reference features near `geometry` once, for the largest
        relevant distance, so that `process` can reuse them for every
        relevant distance (passed as ``reference_context``).

        Processors tune what is preselected with `uses_reference_elements`
        and `preselect_reference_union`.
        """
        if geometry is None or geometry.is_empty:
            return NO_REFERENCE_CONTEXT
        factor = getattr(self.config, "buffer_multiplication_factor", 1.01)
        outer_buffer = getattr(self.config, "max_outer_buffer", 0)
        search_geom = buffer_pos(
            geometry,
            max_relevant_distance * factor + outer_buffer,
            mitre_limit,
        )
        candidates = reference_data.items.take(
            reference_data.tree.query(search_geom)
        ).tolist()
        elements = None
        # Only the linear/point elements of the candidates, and only when the
        # processor uses them.
        if self.uses_reference_elements(geometry):
            elements = safe_unary_union(
                safe_intersection(
                    self.reference_elements_for_ids(reference_data, candidates),
                    search_geom,
                )
            )
        union = self.preselect_reference_union(
            reference_data, geometry, max_relevant_distance, correction_distance
        )
        return ReferenceContext(candidates=candidates, elements=elements, union=union)

    @staticmethod
    def _candidate_ids(
        reference_context: ReferenceContext, reference_data, search_geom
    ) -> list:
        """The preselected candidates, or the reference ids near `search_geom`."""
        if reference_context.candidates is not None:
            return reference_context.candidates
        return reference_data.items.take(
            reference_data.tree.query(search_geom)
        ).tolist()

    def _directed_reference_index(self, reference_data, reference_ids):
        """
        Feature records and the direction lookup (one-way segments) of the
        given reference features, for directed network processing. The lookup
        is cached per set of reference ids (bounded).
        """
        records = []
        ids = []
        for key_ref in reference_ids:
            feat = reference_data.features.get(key_ref)
            if feat is None:
                continue
            feat_geom = feat.geometry
            if feat_geom is None or feat_geom.is_empty:
                continue
            ids.append(key_ref)
            records.append(
                {
                    "id": key_ref,
                    "geometry": feat_geom,
                    "properties": feat.properties or {},
                }
            )
        cache_key = (
            id(reference_data.features),
            tuple(ids),
            self.config.network_oneway_field,
            tuple(self.config.network_oneway_forward_values),
            tuple(self.config.network_oneway_reverse_values),
        )
        cache = self.__dict__.setdefault("_directed_ref_index_cache", {})
        index = cache.get(cache_key)
        if index is None:
            index = _build_reference_segment_index(
                reference_feature_records=records,
                oneway_field=self.config.network_oneway_field,
                oneway_forward_values=self.config.network_oneway_forward_values,
                oneway_reverse_values=self.config.network_oneway_reverse_values,
            )
            # One entry per set of reference candidates (per feature when
            # preselected): keep the cache bounded.
            if len(cache) >= 256:
                cache.clear()
            cache[cache_key] = index
        return records, index

    @staticmethod
    def _get_polygonal_reference_union(reference_union: BaseGeometry) -> BaseGeometry:
        if reference_union is None or reference_union.is_empty:
            return GeometryCollection()
        if reference_union.geom_type in {"Polygon", "MultiPolygon"}:
            return reference_union
        polygons = []
        for part in get_parts(reference_union):
            if part is None or part.is_empty:
                continue
            if part.geom_type in {"Polygon", "MultiPolygon"}:
                polygons.append(part)
        if not polygons:
            return GeometryCollection()
        return safe_unary_union(polygons)

    def _get_polygonal_reference_union_cached(
        self, reference_union: BaseGeometry
    ) -> BaseGeometry:
        # Cache on object identity (not id(), which can be reused once a
        # temporary local union is garbage collected). One tuple assignment
        # keeps the cache consistent when threads share this processor.
        cached = self._polygonal_reference_union_cache
        if cached is not None and cached[0] is reference_union:
            return cached[1]
        polygonal_union = self._get_polygonal_reference_union(reference_union)
        self._polygonal_reference_union_cache = (reference_union, polygonal_union)
        return polygonal_union

    @staticmethod
    def _nearby_reference_ids(
        reference_data,
        geometry: BaseGeometry,
        relevant_distance: float,
        correction_distance: float,
        buffer_multiplication_factor: float,
        predicate: str | None = None,
    ):
        search = buffer_pos(
            geometry,
            relevant_distance * buffer_multiplication_factor
            + correction_distance
            + 1.0,
        )
        return reference_data.items.take(
            reference_data.tree.query(search, predicate=predicate)
        )

    @staticmethod
    def _outside_polygon_sentinel(reference_data, geometry: BaseGeometry):
        """
        Reference polygon to use when no reference lies near `geometry`.

        The nearest reference polygon lies outside the search area, so results
        are unchanged, while checks like "does the reference layer have
        polygons" keep their meaning without building the union of the complete
        reference layer. None when the reference layer has no polygons.
        """
        if not reference_data.has_polygons:
            return None
        nearest = reference_data.tree.nearest(geometry)
        if nearest is not None:
            geom = reference_data[reference_data.items[nearest]].geometry
            if isinstance(geom, (Polygon, MultiPolygon)):
                return geom
        # Mixed layer whose nearest feature is not polygonal (rare).
        return ReferenceMixin._get_polygonal_reference_union(reference_data.union)

    @staticmethod
    def local_reference_union(
        reference_data,
        geometry: BaseGeometry,
        relevant_distance: float,
        correction_distance: float,
        buffer_multiplication_factor: float = 1.01,
        predicate: str | None = None,
    ) -> BaseGeometry:
        """
        Union of only the reference features near `geometry`.

        Within ``relevant_distance * buffer_multiplication_factor +
        correction_distance`` of the geometry this equals the union of the whole
        reference layer, which is all the processors look at. With
        ``predicate="intersects"`` features that only share the bounding box of
        that search area are skipped too (useful for ring-shaped geometries).
        """
        ids = ReferenceMixin._nearby_reference_ids(
            reference_data,
            geometry,
            relevant_distance,
            correction_distance,
            buffer_multiplication_factor,
            predicate=predicate,
        )
        if len(ids) == 0:
            sentinel = ReferenceMixin._outside_polygon_sentinel(
                reference_data, geometry
            )
            return sentinel if sentinel is not None else GeometryCollection()
        return safe_unary_union([reference_data[k].geometry for k in ids])

    @staticmethod
    def local_polygonal_reference_union(
        reference_data,
        geometry: BaseGeometry,
        relevant_distance: float,
        correction_distance: float,
        buffer_multiplication_factor: float = 1.01,
        reference_union: BaseGeometry | None = None,
    ) -> BaseGeometry:
        """
        Polygonal part of the reference union near `geometry`.

        Local equivalent of ``_get_polygonal_reference_union(reference_data.union)``.
        `reference_union` is a precomputed local union (e.g. by the Aligner for
        all relevant distances); without it only nearby polygons are unioned.
        """
        if reference_union is not None:
            polygonal = ReferenceMixin._get_polygonal_reference_union(reference_union)
        else:
            ids = ReferenceMixin._nearby_reference_ids(
                reference_data,
                geometry,
                relevant_distance,
                correction_distance,
                buffer_multiplication_factor,
            )
            polygons = [
                reference_data[k].geometry
                for k in ids
                if isinstance(reference_data[k].geometry, (Polygon, MultiPolygon))
            ]
            polygonal = (
                ReferenceMixin._get_polygonal_reference_union(
                    safe_unary_union(polygons)
                )
                if polygons
                else GeometryCollection()
            )
        if polygonal.is_empty:
            sentinel = ReferenceMixin._outside_polygon_sentinel(
                reference_data, geometry
            )
            if sentinel is not None:
                return sentinel
        return polygonal

    @staticmethod
    def reference_elements_for_ids(reference_data, ids) -> BaseGeometry:
        """Points/lines (polygon rings as lines) of the given reference features."""
        return extract_points_lines_from_geometry(
            GeometryCollection([reference_data[k].geometry for k in ids])
        )

    def uses_reference_elements(self, geometry: BaseGeometry) -> bool:
        """
        Whether processing `geometry` needs the linear/point reference elements.

        The Aligner only preselects these elements when this returns True.
        Conservative default: True.
        """
        return True

    def preselect_reference_union(
        self,
        reference_data,
        geometry: BaseGeometry,
        max_relevant_distance: float,
        correction_distance: float,
    ) -> BaseGeometry | None:
        """
        Local reference union for `geometry`, computed once by the Aligner and
        reused for all relevant distances (as the union of the
        `ReferenceContext`). None: the processor has no use for it.
        """
        return None
