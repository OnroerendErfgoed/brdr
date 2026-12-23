"""Topology processor: aligns shared arcs to keep topology."""

import threading
from typing import Any

from shapely.geometry.base import BaseGeometry

from brdr.configs import ProcessorConfig
from brdr.enums import ProcessorID
from brdr.feature_data import AlignerFeatureCollection
from brdr.processor.base import BaseProcessor
from brdr.processor.network import NetworkGeometryProcessor
from brdr.topo_utils import _dissolve_topo
from brdr.topo_utils import _TopologyProblemFinder
from brdr.topo_utils import _generate_topo
from brdr.topo_utils import _node_key
from brdr.topo_utils import _resolve_crossing_arcs
from brdr.topo_utils import _resolve_node
from brdr.topo_utils import _topojson_id_to_arcs
from brdr.typings import ProcessResult
from brdr.utils.common import build_reverse_index_wkb
from brdr.utils.common import config_fingerprint
from brdr.utils.common import flatten_iter

# Building the topology cache is expensive: the worker threads of one Aligner
# must not build it at the same time (one lock for all instances, so that a
# processor stays copyable and picklable).
_TOPO_BUILD_LOCK = threading.Lock()
_TOPO_RESOLVE_LOCK = threading.RLock()


class TopologyProcessor(BaseProcessor):
    """
    Processor that aligns geometries while preserving topological relationships.

    Instead of processing features independently, the TopologyProcessor
    decomposes thematic data into unique 'arcs' (shared boundaries). Each arc
    is aligned once using network-based processing, ensuring that shared
    boundaries remain perfectly snapped together in the final output.

    Attributes
    ----------
    processor_id : ProcessorID
        The unique identifier for this processor (ProcessorID.TOPOLOGY).
    thematic_data : AlignerFeatureCollection, optional
        Cached reference to the full thematic dataset used for topology building.
    topo_thematic : dict, optional
        The generated TopoJSON-like structure of the thematic data.
    thematic_geometries_to_process : dict, optional
        Mapping of arc IDs to their respective LineString geometries.
    id_to_arcs : dict, optional
        Mapping of feature IDs to the list of arc IDs that form their boundary.
    wkb_to_id : dict, optional
        Reverse index mapping geometry WKB strings to feature IDs.
    """

    processor_id = ProcessorID.TOPOLOGY

    def __init__(self, config: ProcessorConfig, feedback: Any = None):
        """
        Initializes the TopologyProcessor with internal cache storage.
        """
        super().__init__(config, feedback)
        self.thematic_data = None
        self.topo_thematic = None
        self.thematic_geometries_to_process = None
        self.id_to_arcs = None
        self.wkb_to_id = None
        self.wkb_to_ids = None
        self._resolved_cache = {}

    def _process_core(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        mitre_limit: float,
        correction_distance: float,
        relevant_distance: float,
        thematic_data: AlignerFeatureCollection,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        Aligns a geometry by processing its topological arcs.

        This method identifies which unique arcs belong to the input geometry,
        aligns those arcs using the `NetworkGeometryProcessor`, and then
        reconstructs the final geometry.

        Parameters
        ----------
        input_geometry : BaseGeometry
            The specific thematic geometry to align.
        reference_data : AlignerFeatureCollection
            The reference dataset used for alignment.
        mitre_limit : float
            Mitre limit for buffering operations.
        correction_distance : float
            Distance used for cleaning and noise reduction.
        relevant_distance : float
            The maximum distance for alignment.
        thematic_data : AlignerFeatureCollection
            The full thematic collection required to build/query the topology.
        **kwargs : Any
            Additional arguments.

        Returns
        -------
        ProcessResult
            The reconstructed geometry where shared boundaries are consistently aligned.

        Notes
        -----
        The topological workflow ensures "gapless" alignment:



        ```{mermaid}
        graph TD
            In[Input Geometry] --> Cache{Cache Built?}
            Cache -- No --> Build[Build Topology: Extract Arcs]
            Build --> Cache
            Cache -- Yes --> Map[Map Geometry to Arc IDs]
            Map --> Loop[For each unique Arc]
            Loop --> Net[Align Arc via NetworkProcessor]
            Net --> Loop
            Loop --> Dissolve[Reconstruct Polygon from Aligned Arcs]
            Dissolve --> End[Final ProcessResult]
        ```
        """
        self.check_area_limit(input_geometry)
        self._build_topo_cache(thematic_data)

        # Identify the feature ID. Prefer explicit thematic_id from caller to
        # avoid ambiguity when multiple thematic features share identical WKB.
        id_thematic = kwargs.get("thematic_id")
        if id_thematic is None:
            candidates = self.wkb_to_ids.get(input_geometry.wkb, [])
            if len(candidates) == 1:
                id_thematic = candidates[0]
            elif len(candidates) > 1:
                raise ValueError(
                    "Ambiguous topology lookup: multiple thematic features share "
                    "the same geometry WKB. Provide thematic_id explicitly."
                )
            else:
                raise KeyError("Input geometry not found in thematic topology cache.")

        # All arcs of the dataset are aligned once per set of parameters,
        # their ends fixed to one position per node and crossing arcs
        # resolved, so that neighbours agree (#420, #421).
        resolved = self._resolve_arcs(
            reference_data=reference_data,
            mitre_limit=mitre_limit,
            correction_distance=correction_distance,
            relevant_distance=relevant_distance,
        )
        result = resolved["results"].get(id_thematic)
        if result is not None and input_geometry.equals_exact(
            self.thematic_data.features[id_thematic].geometry, 0
        ):
            return result
        return self._dissolve_feature(
            id_thematic, input_geometry, resolved, relevant_distance
        )

    def _dissolve_feature(
        self, id_thematic, input_geometry, resolved, relevant_distance
    ) -> ProcessResult:
        """Reconstructs one feature from the resolved arcs."""
        process_results = {}
        for key in flatten_iter(self.id_to_arcs[id_thematic]):
            # TopoJSON refers to an arc used in reverse as ~index (-index - 1)
            key = key if key >= 0 else ~key
            process_results[key] = {relevant_distance: resolved["arcs"][key]}
        return _dissolve_topo(
            id_thematic,
            process_results,
            input_geometry,
            self.thematic_geometries_to_process,
            self.topo_thematic,
            relevant_distance,
            node_positions=resolved["node_positions"],
        )

    def _resolve_arcs(
        self,
        *,
        reference_data: AlignerFeatureCollection,
        mitre_limit: float,
        correction_distance: float,
        relevant_distance: float,
    ) -> dict:
        """
        Aligns all arcs for one set of parameters (cached).

        Every arc is aligned on its own (``NetworkGeometryProcessor``). Then the
        node positions are resolved (one position per node) and the ends of the
        aligned arcs are set to them (#420). Aligned arcs that cross another
        aligned arc are replaced by their original arc, with the ends at the
        node positions (#421).

        Returns
        -------
        dict
            ``{"node_positions": {...}, "arcs": {arc_id: process_result}}``; an
            arc that keeps its original geometry has ``{"result": None}``; an aligned arc returned to its original
            geometry to keep the topology valid also has ``"reverted": True``.
        """
        cache_key = (
            float(relevant_distance),
            float(correction_distance),
            float(mitre_limit),
            (config_fingerprint(self.config),),
        )
        features = reference_data.features
        with _TOPO_RESOLVE_LOCK:
            cached = self._resolved_cache.get(cache_key)
            # The entry keeps the features object alive and is compared by
            # identity: an `id()` can be reused after a reference reload.
            if cached is not None and cached[0] is features:
                return cached[1]
            processor = self._delegate(NetworkGeometryProcessor)
            arcs = {}
            for key, geometry in self.thematic_geometries_to_process.items():
                arcs[key] = processor.process(
                    correction_distance=correction_distance,
                    mitre_limit=mitre_limit,
                    reference_data=reference_data,
                    input_geometry=geometry,
                    relevant_distance=relevant_distance,
                )
            node_positions = {}
            for geometry in self.thematic_geometries_to_process.values():
                for coord in (geometry.coords[0], geometry.coords[-1]):
                    node = _node_key(coord)
                    if node not in node_positions:
                        node_positions[node] = _resolve_node(
                            node, reference_data, relevant_distance
                        )
            arcs = _resolve_crossing_arcs(
                arcs,
                self.thematic_geometries_to_process,
                node_positions,
            )
            resolved = {
                "node_positions": node_positions,
                "arcs": arcs,
                "results": {},
            }
            self._resolve_overlaps(resolved, relevant_distance)
            self._resolved_cache[cache_key] = (features, resolved)
            return resolved

    def _resolve_overlaps(self, resolved: dict, relevant_distance: float) -> None:
        """
        Reconstructs all features from the resolved arcs and keeps the
        results in ``resolved["results"]``. A feature that is not a valid
        polygon, or that overlaps a neighbour, is repaired by returning one of
        the aligned arcs around the problem to its original geometry (the arc
        that moved furthest), until no problem is left or no aligned arc is
        left to return (#421).
        """
        features = self.thematic_data.features
        arc_ids = {
            key: sorted(
                {k if k >= 0 else ~k for k in flatten_iter(self.id_to_arcs[key])}
            )
            for key in features
        }
        results = resolved["results"]
        for key, feature in features.items():
            results[key] = self._dissolve_feature(
                key, feature.geometry, resolved, relevant_distance
            )
        # Arc -> features that use it, to rebuild only those after a revert
        arc_features = {}
        for key, arcs in arc_ids.items():
            for arc in arcs:
                arc_features.setdefault(arc, []).append(key)
        # Incremental: after a revert only the changed features are checked
        # again, not every pair of features (#486).
        finder = _TopologyProblemFinder(results, features)
        for _ in range(len(self.thematic_geometries_to_process) + 1):
            problem = finder.first()
            if problem is None:
                return
            involved, area = problem
            candidates = [
                arc
                for key in involved
                for arc in arc_ids[key]
                if resolved["arcs"][arc]["result"] is not None
            ]
            if not candidates:
                return
            # Prefer arcs that touch the problem area
            near = [
                arc
                for arc in candidates
                if self.thematic_geometries_to_process[arc].distance(area)
                <= relevant_distance
            ]
            candidates = near or candidates
            bad = max(
                candidates,
                key=lambda arc: resolved["arcs"][arc]["result"].hausdorff_distance(
                    self.thematic_geometries_to_process[arc]
                ),
            )
            resolved["arcs"][bad] = {"result": None, "reverted": True}
            changed = arc_features.get(bad, [])
            for key in changed:
                results[key] = self._dissolve_feature(
                    key, features[key].geometry, resolved, relevant_distance
                )
            finder.update(changed)

    def _build_topo_cache(self, thematic_data: AlignerFeatureCollection):
        """
        Builds and caches the topological structure of the thematic data.

        This is an expensive operation performed only once per dataset change.
        It decomposes all features into a set of non-overlapping arcs.

        Parameters
        ----------
        thematic_data : AlignerFeatureCollection
            The dataset to analyze for shared boundaries.

        Notes
        -----
        The cache consists of:
        1. A TopoJSON-like structure (`topo_thematic`).
        2. A mapping of arc IDs to LineStrings (`thematic_geometries_to_process`).
        3. A reverse index for quick feature lookup.
        """
        if self.thematic_data is not None and thematic_data == self.thematic_data:
            return
        with _TOPO_BUILD_LOCK:
            # Built by another thread in the meantime?
            if self.thematic_data is not None and thematic_data == self.thematic_data:
                return
            geometries_to_process, topo_thematic = _generate_topo(thematic_data)
            wkb_to_ids = {}
            for key, feat in thematic_data.features.items():
                wkb_to_ids.setdefault(feat.geometry.wkb, []).append(key)
            self.thematic_geometries_to_process = geometries_to_process
            self.topo_thematic = topo_thematic
            self.wkb_to_id = build_reverse_index_wkb(
                {key: feat.geometry for key, feat in thematic_data.features.items()}
            )
            self.wkb_to_ids = wkb_to_ids
            self.id_to_arcs = _topojson_id_to_arcs(topo_thematic)
            self._resolved_cache = {}
            # Last: other threads use the cache once this is set.
            self.thematic_data = thematic_data
