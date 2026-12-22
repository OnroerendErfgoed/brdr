from dataclasses import dataclass
from typing import Optional

from brdr.constants import DEFAULT_ANGLE_THRESHOLD_DEGREES
from brdr.enums import OpenDomainStrategy, DiffMetric, SnapStrategy


@dataclass
class ProcessorConfig:
    """
    Configuration for the geometric preprocessing of polygons in the brdr pipeline.

    Parameters
    ----------
    multi_as_single_modus : bool, default True
        Modus to handle multipolygons. If True, input multipolygons are split into
        single polygons for processing and merged back afterward. If False,
        multipolygons are processed as a single unit. The Network and
        DirectedNetwork processors always route per part and ignore this flag.
    max_outer_buffer: int, default 50
        Buffer size used to define the outer processing band around thematic geometry.
    od_strategy : OpenDomainStrategy, default OpenDomainStrategy.SNAP_ALL_SIDE
        The strategy used to determine how to handle information outside the
        reference polygons (Open Domain). For datasets without polygonal
        reference coverage (only lines/points), open-domain effects are limited.
    threshold_overlap_percentage : int, default 50
        Threshold (%) to determine if a reference polygon should be included
        when no relevant intersections or differences exist. If set to -1,
        the original border is returned in such cases.
    threshold_exclusion_area : int, default 0
        Area in square meters ($m^2$) below which candidate reference polygons
        are excluded from processing.
    threshold_exclusion_percentage : int, default 0
        Overlap percentage below which candidate reference polygons are excluded.
    threshold_inclusion_percentage : int, default 100
        Percentage threshold above which a reference polygon is automatically
        included in the alignment process.
    buffer_multiplication_factor : float, default 1.01
        Factor used to buffer thematic objects when searching for reference
        borders (buffer = factor * relevant_distance).
    threshold_circle_ratio : float, default 0.98
        Threshold to exclude circular geometries based on the Polsby-Popper
        algorithm (where 1.0 is a perfect circle).
    snap_strategy : SnapStrategy, default SnapStrategy.PREFER_VERTICES
        The primary strategy used for snapping geometry vertices to the reference. When alignment is done by 'SnapGeometryProcessor', This strategy will be applied
    snap_max_segment_length : int, default 2
        The maximum segment length allowed during the snapping process. When alignment is done by 'SnapGeometryProcessor', the input geometry (line, linear ring,...) will be split up by default in parts of max X meter
    angle_threshold_degrees : float, default 120.0
        Angle threshold used by `SnapStrategy.PREFER_ENDS_AND_ANGLES` and by
        the AnchorGeometryProcessor for its sharp-angle anchors. Vertices with
        an interior angle smaller than or equal to this threshold are
        considered angle-priority vertices (or sharp-angle anchors).
    max_anchor_distance : float, default 100.0
        Maximum spacing (meters) for periodic anchor points on long, mostly
        straight thematic lines in AnchorGeometryProcessor.
    network_use_directed_graph : bool, default False
        If True, the NetworkGeometryProcessor builds a directed graph and can
        enforce one-way constraints from reference feature attributes.
    network_graph_backend : str, default "auto"
        Graph backend for path searches in network-style processing: "auto",
        "rustworkx" or "networkx". "auto" uses `rustworkx` when it is installed
        and falls back to `networkx` otherwise (e.g. in WebAssembly/Pyodide).
        An explicit "rustworkx" that is not installed also falls back to
        `networkx`, with a warning. Both backends give the same results.
    network_oneway_field : str, default "oneway"
        Attribute name used on reference features to indicate one-way behavior.
    network_oneway_forward_values : tuple[str, ...], default ("yes", "1", "true", "forward")
        Case-insensitive values interpreted as one-way in feature line direction.
    network_oneway_reverse_values : tuple[str, ...], default ("-1", "reverse", "backward")
        Case-insensitive values interpreted as one-way against feature line direction.
    network_allow_connector_edges_when_directed : bool, default True
        If True, synthetic connector edges remain enabled in directed mode.
    network_directed_connector_penalty_factor : float, default 10.0
        Multiplier applied to connector edge lengths in directed mode.
    network_max_paths : int or None, default 50
        Network, DirectedNetwork and Anchor processors: the maximum number of
        candidate paths between the start and end node of a line (Anchor:
        between two anchors) that are compared with it; the candidate with
        the smallest mean vertex distance is the result. When there are at
        most this many paths, all are compared. Otherwise the Network
        processors try the candidates from the one that follows the line most
        closely (edge length times distance to the line) onwards, and on long
        lines stop earlier, after a fixed budget of shortest-path searches;
        the Anchor processor tries them from short to long, without budget.
        None restores the depth-first search over at most 1001 simple paths
        of brdr 0.19, which can take very long on long lines in a meshed
        network. Closed lines (polygon rings) are not affected.
    network_corridor_factor : float or None, default 2.0
        Network, DirectedNetwork and Anchor processors: only the graph nodes
        within ``network_corridor_factor * relevant_distance`` (at least 2 m)
        of a line (Anchor: of the straight segment between two anchors) are
        used in its path search. None uses the whole graph (as in brdr 0.19).
    network_path_scoring : str, default "distance"
        Network, DirectedNetwork and Anchor processors: how the candidate
        paths are compared with the line; the candidate with the lowest score
        is the result. "distance" (the criterion of brdr 0.19): mean distance
        of the vertices of both lines to the other line. "hausdorff": largest
        deviation. "frechet": discrete Frechet distance (also respects the
        order along the line). "turning_angle": mean heading difference in
        degrees along the line, independent of the position. Only geometry is
        used. Own strategies: `brdr.path_scoring.register_path_scorer`.
    partial_snapping : bool, default False
        Whether to allow snapping of individual segments rather than the
        entire geometry.
    partial_snap_strategy : SnapStrategy, default SnapStrategy.PREFER_VERTICES
        The strategy used specifically for partial snapping operations. When snapping of partial geometries (geom_x) is executed, This strategy will be applied.
    partial_snap_max_segment_length : int, default 2
        The maximum segment length allowed during partial snapping. When real snapping of vertices is used, the input geometry will be split up by default in parts of max X meter
    area_limit : int, optional
        Maximum area (m²) of a thematic geometry. A larger geometry is not
        processed: a warning is logged and its result is None (in `evaluate`
        it gets `Evaluation.TO_CHECK_NO_PREDICTION`).
    """

    multi_as_single_modus: bool = True
    max_outer_buffer: int = 50
    od_strategy: OpenDomainStrategy = OpenDomainStrategy.SNAP_ALL_SIDE
    threshold_overlap_percentage: int = 50
    threshold_exclusion_area: int = 0
    threshold_exclusion_percentage: int = 0
    threshold_inclusion_percentage: int = 100
    buffer_multiplication_factor: float = 1.01
    threshold_circle_ratio: float = 0.98
    snap_strategy: SnapStrategy = SnapStrategy.PREFER_VERTICES
    snap_max_segment_length: int = 2
    angle_threshold_degrees: float = DEFAULT_ANGLE_THRESHOLD_DEGREES
    max_anchor_distance: float = 100.0
    network_use_directed_graph: bool = False
    network_graph_backend: str = "auto"
    network_oneway_field: str = "oneway"
    network_oneway_forward_values: tuple[str, ...] = ("yes", "1", "true", "forward")
    network_oneway_reverse_values: tuple[str, ...] = ("-1", "reverse", "backward")
    network_allow_connector_edges_when_directed: bool = True
    network_directed_connector_penalty_factor: float = 10.0
    network_max_paths: Optional[int] = 50
    network_corridor_factor: Optional[float] = 2.0
    network_path_scoring: str = "distance"
    partial_snapping: bool = False
    partial_snap_strategy: SnapStrategy = SnapStrategy.PREFER_VERTICES
    partial_snap_max_segment_length: int = 2
    area_limit: Optional[int] = None


@dataclass
class AlignerConfig:
    """
    Configuration for the alignment and correction of spatial boundaries.

    Parameters
    ----------
    correction_distance : float, default 0.01
        Small technical tolerance (m) used to clean up results (removing
        slivers and noise with a negative/positive buffer) and in geometric
        comparisons. Not the alignment distance (that is the relevant
        distance).
    diff_metric : DiffMetric, default DiffMetric.SYMMETRICAL_AREA_CHANGE
        The metric used in `predict`/`evaluate` to measure the difference
        between the original geometry and the result at each relevant
        distance. Applies to polygons; lines use
        `DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES` unless a length metric is
        set, and points always use `DiffMetric.TOTAL_DISTANCE`.
    mitre_limit : float, default 10
        The miter ratio limit for buffering. Controls the maximum length of
        join corners to prevent spikes in sharp angles. Corners exceeding
        this ratio are beveled.
    max_workers : int, optional
        The maximum number of parallel worker threads. If None, Python's
        default for a thread pool is used; -1 processes serially (no threads).
    log_metadata : bool, default False
        If True, detailed metadata about the alignment process will be added to ProcessResult
    add_observations : bool, default False
        If True, observations of the resulting geometry are added to metadata.
    profile_performance : bool, default False
        If True, collect lightweight runtime metrics during processing.
    line_stability_tolerance : float, default 0.5
        Tolerance (in CRS units) used to detect stable predictions for lines
        (`DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES`): each result is compared
        with the first result of the current stable stretch, and counts as
        unchanged while it stays within this distance of it.
    reuse_equal_results : bool, default True
        When processing several relevant distances, compute the result once
        for consecutive distances where it cannot change (processors that
        support it: Dieussaert, and the default processor for polygons) and
        reuse it; only the fields that depend on the distance itself are
        computed per distance. Same results, faster `predict`/`evaluate`.
    """

    correction_distance: float = 0.01
    diff_metric: DiffMetric = DiffMetric.SYMMETRICAL_AREA_CHANGE
    mitre_limit: float = 10
    max_workers: Optional[int] = None
    log_metadata: bool = False
    add_observations: bool = False
    profile_performance: bool = False
    line_stability_tolerance: float = 0.5
    reuse_equal_results: bool = True
