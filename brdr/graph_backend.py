"""Graph backend facade: NetworkX graphs, optionally accelerated by rustworkx.

All graphs are stored as NetworkX graphs, so the full NetworkX graph API keeps
working everywhere in brdr. When the ``rustworkx`` backend is active, the
path-search functions in this module (``has_path``, ``shortest_path``,
``shortest_path_length``, ``single_source_dijkstra_path_length`` and
``astar_path``) run on a cached rustworkx copy of the graph instead.

``rustworkx`` is optional. With the default backend ``"auto"`` brdr uses it when
it can be imported and silently falls back to NetworkX otherwise (for example
in WebAssembly/Pyodide, where no rustworkx build exists). Asking for
``"rustworkx"`` explicitly while it is not installed logs a single warning and
falls back to NetworkX as well.

Both backends return the same results, following NetworkX semantics, with one
exception: when several paths have exactly the same cost, the two backends may
pick a different (equally short) one.
"""

from __future__ import annotations

import heapq
import itertools
from typing import Any

import networkx as nx

from brdr.logger import LOGGER

try:
    import rustworkx as rx
except ImportError:  # pragma: no cover - depends on the environment
    rx = None

NoPath = nx.NetworkXNoPath
NodeNotFound = nx.NodeNotFound
GraphError = nx.NetworkXError

AUTO_BACKEND = "auto"
DEFAULT_BACKEND = AUTO_BACKEND
SUPPORTED_BACKENDS = frozenset({AUTO_BACKEND, "networkx", "rustworkx"})

_MUTATING_GRAPH_METHODS = frozenset(
    {
        "add_edge",
        "add_edges_from",
        "add_node",
        "add_nodes_from",
        "add_weighted_edges_from",
        "clear",
        "clear_edges",
        "remove_edge",
        "remove_edges_from",
        "remove_node",
        "remove_nodes_from",
        "update",
    }
)
_warned_fallbacks: set[str] = set()


# --------------------------------------------------------------------------
# Backend selection
# --------------------------------------------------------------------------


def normalize_backend_name(backend: str | None) -> str:
    backend_name = (backend or DEFAULT_BACKEND).strip().lower()
    if backend_name not in SUPPORTED_BACKENDS:
        supported = ", ".join(sorted(SUPPORTED_BACKENDS))
        raise ValueError(
            f"Unsupported graph backend '{backend_name}'. Supported backends: {supported}."
        )
    return backend_name


def is_backend_available(backend: str | None) -> bool:
    """Return True if ``backend`` can run natively in this environment."""
    if normalize_backend_name(backend) == "rustworkx":
        return rx is not None
    return True


def resolve_backend(backend: str | None = None) -> str:
    """Resolve a backend preference to the backend that will actually run.

    Returns ``"rustworkx"`` or ``"networkx"``. ``"auto"`` (the default) picks
    rustworkx when it is installed. An explicit ``"rustworkx"`` that is not
    installed falls back to NetworkX with a one-time warning.
    """
    backend_name = normalize_backend_name(backend)
    if backend_name == AUTO_BACKEND:
        return "rustworkx" if rx is not None else "networkx"
    if backend_name == "rustworkx" and rx is None:
        if backend_name not in _warned_fallbacks:
            _warned_fallbacks.add(backend_name)
            LOGGER.warning(
                "Graph backend 'rustworkx' was requested but is not installed; "
                "falling back to 'networkx' (results are the same, only slower)."
            )
        return "networkx"
    return backend_name


# --------------------------------------------------------------------------
# Graph wrapper
# --------------------------------------------------------------------------


class BackendGraph:
    """A NetworkX graph that remembers which backend runs its path searches.

    All attributes and methods of the wrapped NetworkX graph are available.
    Mutations through the wrapper (``add_edge``, ``remove_node``, ...)
    invalidate the cached rustworkx copy. Subgraph views share the version
    counter of the graph they view, so a view never answers from a stale copy
    after its base graph changed. Edge attribute values are read live, so
    ``G[u][v]["length"] = x`` needs no invalidation. Mutating the result of
    ``unwrap()`` directly bypasses the invalidation and should be avoided.
    """

    def __init__(
        self,
        *,
        directed: bool = False,
        backend: str | None = DEFAULT_BACKEND,
        graph=None,
        _root: BackendGraph | None = None,
    ):
        self.backend = resolve_backend(backend)
        self._graph = graph if graph is not None else _new_networkx_graph(directed)
        self.directed = self._graph.is_directed()
        self._root = _root if _root is not None else self
        self._version = 0
        self._rx_cache = None

    def __getattr__(self, name: str):
        # Only called for attributes not found on the wrapper itself. Guard
        # against recursion while the object is being unpickled/copied, when
        # ``_graph`` does not exist yet.
        if name.startswith("__") or "_graph" not in self.__dict__:
            raise AttributeError(name)
        attr = getattr(self._graph, name)
        if name not in _MUTATING_GRAPH_METHODS or not callable(attr):
            return attr

        def wrapped(*args, **kwargs):
            result = attr(*args, **kwargs)
            self._mark_mutated()
            return result

        return wrapped

    # The methods the network processor calls most often, defined directly:
    # going through ``__getattr__`` (and a wrapper closure for mutations) for
    # every call costs more than the NetworkX operation itself.
    def is_directed(self) -> bool:
        return self.directed

    def has_node(self, n) -> bool:
        return self._graph.has_node(n)

    def has_edge(self, u, v) -> bool:
        return self._graph.has_edge(u, v)

    def get_edge_data(self, u, v, default=None):
        return self._graph.get_edge_data(u, v, default)

    @property
    def nodes(self):
        return self._graph.nodes

    @property
    def edges(self):
        return self._graph.edges

    def add_node(self, node_for_adding, **attr):
        self._graph.add_node(node_for_adding, **attr)
        self._mark_mutated()

    def add_edge(self, u_of_edge, v_of_edge, **attr):
        self._graph.add_edge(u_of_edge, v_of_edge, **attr)
        self._mark_mutated()

    def remove_edge(self, u, v):
        self._graph.remove_edge(u, v)
        self._mark_mutated()

    def __getstate__(self):
        state = self.__dict__.copy()
        state["_rx_cache"] = None
        if state.get("_root") is self:
            state["_root"] = None
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        if self._root is None:
            self._root = self

    def __contains__(self, item) -> bool:
        return item in self._graph

    def __iter__(self):
        return iter(self._graph)

    def __len__(self) -> int:
        return len(self._graph)

    def __getitem__(self, key):
        return self._graph[key]

    def _wrap(self, graph, *, view: bool):
        cls = DiGraph if graph.is_directed() else Graph
        return cls(
            backend=self.backend, graph=graph, _root=self._root if view else None
        )

    def copy(self):
        return self._wrap(self._graph.copy(), view=False)

    def to_undirected(self):
        return self._wrap(self._graph.to_undirected(), view=False)

    def subgraph(self, nodes):
        return self._wrap(self._graph.subgraph(nodes), view=True)

    def edge_subgraph(self, edges):
        return self._wrap(self._graph.edge_subgraph(edges), view=True)

    def _mark_mutated(self):
        self._root._version += 1

    def unwrap(self):
        return self._graph


class Graph(BackendGraph):
    def __init__(
        self, *, backend: str | None = DEFAULT_BACKEND, graph=None, _root=None
    ):
        super().__init__(directed=False, backend=backend, graph=graph, _root=_root)


class DiGraph(BackendGraph):
    def __init__(
        self, *, backend: str | None = DEFAULT_BACKEND, graph=None, _root=None
    ):
        super().__init__(directed=True, backend=backend, graph=graph, _root=_root)


def _new_networkx_graph(directed: bool):
    return nx.DiGraph() if directed else nx.Graph()


def new_graph(*, directed: bool = False, backend: str | None = DEFAULT_BACKEND):
    return DiGraph(backend=backend) if directed else Graph(backend=backend)


def unwrap_graph(graph):
    return graph.unwrap() if isinstance(graph, BackendGraph) else graph


def backend_name(graph) -> str:
    """The backend that runs path searches on ``graph``.

    Plain NetworkX graphs (not created through this module) always use
    NetworkX: they have no place to cache a rustworkx copy, and converting
    the whole graph for every query would cost more than it saves.
    """
    if isinstance(graph, BackendGraph):
        return graph.backend
    return "networkx"


# --------------------------------------------------------------------------
# rustworkx adapter
# --------------------------------------------------------------------------


def _use_rustworkx(graph) -> bool:
    return backend_name(graph) == "rustworkx" and rx is not None


def _materialize_rustworkx_graph(base_graph):
    """Copy a NetworkX graph into a rustworkx ``PyDiGraph``.

    Undirected graphs get an edge in both directions, so the weight function
    sees ``(u, v)`` in the direction of travel, exactly like NetworkX. Edge
    payloads are ``(u, v, attrs)``, where ``attrs`` is the NetworkX attribute
    dict itself, not a copy.
    """
    rx_graph = rx.PyDiGraph(multigraph=False)
    nodes = list(base_graph.nodes)
    indices = rx_graph.add_nodes_from(nodes)
    node_to_index = dict(zip(nodes, indices))
    index_to_node = dict(zip(indices, nodes))

    directed = base_graph.is_directed()
    edges = []
    for u, v, attrs in base_graph.edges(data=True):
        iu, iv = node_to_index[u], node_to_index[v]
        edges.append((iu, iv, (u, v, attrs)))
        if not directed and iu != iv:
            edges.append((iv, iu, (v, u, attrs)))
    rx_graph.add_edges_from(edges)
    return rx_graph, node_to_index, index_to_node


def _rustworkx_view(graph):
    version = graph._root._version
    cache = graph._rx_cache
    if cache is None or cache[0] != version:
        cache = (version, *_materialize_rustworkx_graph(graph.unwrap()))
        graph._rx_cache = cache
    return cache[1], cache[2], cache[3]


class _HiddenEdge(Exception):
    """A weight function returned None: NetworkX treats that edge as absent."""


def _rustworkx_cost_fn(weight):
    if callable(weight):

        def cost(payload):
            value = weight(payload[0], payload[1], payload[2])
            if value is None:
                raise _HiddenEdge
            return float(value)

        return cost
    if weight is None:
        return lambda _payload: 1.0
    if isinstance(weight, str):
        return lambda payload: float(payload[2].get(weight, 1))
    constant = float(weight)
    return lambda _payload: constant


def _call_rustworkx(fn, *args, **kwargs):
    try:
        return fn(*args, **kwargs)
    except BaseException as exc:
        # rustworkx re-raises callback errors, sometimes wrapped; look for ours.
        cause = exc
        while cause is not None:
            if isinstance(cause, _HiddenEdge):
                raise _HiddenEdge from exc
            cause = cause.__cause__ or cause.__context__
        raise


def _can_use_rustworkx(graph, *nodes) -> bool:
    """Use rustworkx only for the plain case; NetworkX handles edge cases.

    Missing nodes and ``source == target`` are delegated to NetworkX so both
    backends raise and return exactly the same thing there.
    """
    if not _use_rustworkx(graph):
        return False
    base = graph.unwrap()
    if any(node not in base for node in nodes):
        return False
    return len(nodes) < 2 or nodes[0] != nodes[1]


# --------------------------------------------------------------------------
# Graph algorithms (NetworkX semantics on both backends)
# --------------------------------------------------------------------------


def connected_components(graph):
    return nx.connected_components(unwrap_graph(graph))


def weakly_connected_components(graph):
    return nx.weakly_connected_components(unwrap_graph(graph))


def is_forest(graph) -> bool:
    return nx.is_forest(unwrap_graph(graph))


def relabel_nodes(graph, mapping: dict[Any, Any], *, copy: bool = False):
    """Relabel nodes in place (``copy=False``) or return a relabelled copy."""
    result = nx.relabel_nodes(unwrap_graph(graph), mapping, copy=copy)
    if not isinstance(graph, BackendGraph):
        return result if copy else None
    if copy:
        return graph._wrap(result, view=False)
    graph._mark_mutated()
    return None


def selfloop_edges(graph):
    return nx.selfloop_edges(unwrap_graph(graph))


def has_path(graph, source, target) -> bool:
    """True if a path exists; False (not an error) if either node is missing."""
    base = unwrap_graph(graph)
    if source not in base or target not in base:
        return False
    if not _can_use_rustworkx(graph, source, target):
        return nx.has_path(base, source, target)
    rx_graph, node_to_index, _ = _rustworkx_view(graph)
    return bool(rx.has_path(rx_graph, node_to_index[source], node_to_index[target]))


def shortest_path(graph, source, target, weight=None):
    if _can_use_rustworkx(graph, source, target):
        rx_graph, node_to_index, index_to_node = _rustworkx_view(graph)
        target_index = node_to_index[target]
        try:
            paths = _call_rustworkx(
                rx.dijkstra_shortest_paths,
                rx_graph,
                node_to_index[source],
                target_index,
                _rustworkx_cost_fn(weight),
            )
        except _HiddenEdge:
            pass  # rare: let NetworkX handle hidden edges
        else:
            if target_index not in paths:
                raise NoPath(f"Node {target} not reachable from {source}")
            return [index_to_node[idx] for idx in paths[target_index]]
    return nx.shortest_path(
        unwrap_graph(graph), source=source, target=target, weight=weight
    )


def single_source_shortest_paths(graph, source, weight=None):
    """Shortest paths from ``source`` to every reachable node (source
    excluded), or None when the graph does not use rustworkx.

    The path to a target is the one ``shortest_path(graph, source, target,
    weight)`` returns on rustworkx: Dijkstra fixes the path of a node when it
    is settled, and ``shortest_path`` only stops searching at that moment.
    """
    if not _can_use_rustworkx(graph, source):
        return None
    rx_graph, node_to_index, index_to_node = _rustworkx_view(graph)
    try:
        paths = _call_rustworkx(
            rx.dijkstra_shortest_paths,
            rx_graph,
            node_to_index[source],
            None,
            _rustworkx_cost_fn(weight),
        )
    except _HiddenEdge:
        return None
    return {
        index_to_node[target]: [index_to_node[idx] for idx in path]
        for target, path in paths.items()
        if target != node_to_index[source]
    }


def shortest_path_length(graph, source, target, weight=None):
    if _can_use_rustworkx(graph, source, target):
        rx_graph, node_to_index, _ = _rustworkx_view(graph)
        target_index = node_to_index[target]
        try:
            # goal: stop as soon as the target is settled instead of
            # computing the distance to every node.
            lengths = _call_rustworkx(
                rx.dijkstra_shortest_path_lengths,
                rx_graph,
                node_to_index[source],
                _rustworkx_cost_fn(weight),
                goal=target_index,
            )
        except _HiddenEdge:
            pass
        else:
            if target_index not in lengths:
                raise NoPath(f"Node {target} not reachable from {source}")
            length = lengths[target_index]
            return int(length) if weight is None else length
    return nx.shortest_path_length(
        unwrap_graph(graph), source=source, target=target, weight=weight
    )


def single_source_dijkstra_path_length(graph, source, weight=None):
    """Distances from ``source`` (included, at 0), nearest first."""
    if _can_use_rustworkx(graph, source):
        rx_graph, node_to_index, index_to_node = _rustworkx_view(graph)
        try:
            lengths = _call_rustworkx(
                rx.dijkstra_shortest_path_lengths,
                rx_graph,
                node_to_index[source],
                _rustworkx_cost_fn(weight),
            )
        except _HiddenEdge:
            pass
        else:
            result = {source: 0}
            for idx, dist in sorted(lengths.items(), key=lambda item: item[1]):
                result[index_to_node[idx]] = dist
            return result
    return nx.single_source_dijkstra_path_length(
        unwrap_graph(graph), source, weight=weight
    )


def all_simple_paths(graph, source, target, cutoff=None):
    """Always NetworkX: it yields paths lazily, in depth-first order.

    Callers stop after a limited number of paths. ``rx.all_simple_paths``
    builds the complete list first, which grows exponentially with ``cutoff``
    on meshed networks, and counts ``cutoff`` in nodes instead of edges.
    """
    return nx.all_simple_paths(unwrap_graph(graph), source, target, cutoff=cutoff)


_EXHAUSTED = object()


def all_simple_paths_within_budget(graph, source, target, max_paths, max_steps):
    """
    All simple paths from ``source`` to ``target`` in depth-first order, or
    None when there are more than ``max_paths`` of them or when finding them
    takes more than ``max_steps`` steps (one step per edge followed).

    A cheap first try before a shortest-first search: on a network with few
    alternative routes the depth-first search ends after a few steps, while
    Yen's algorithm needs a shortest-path search per node of every path to
    prove that there is no next path. On a meshed network the number of
    partial paths grows exponentially and the budget stops the search early.
    """
    nx_graph = unwrap_graph(graph)
    if source not in nx_graph:
        raise NodeNotFound(f"source node {source} not in graph")
    if target not in nx_graph:
        raise NodeNotFound(f"target node {target} not in graph")
    if source == target:
        return []
    adjacency = nx_graph.succ if nx_graph.is_directed() else nx_graph.adj
    paths = []
    on_path = {source: None}  # insertion-ordered: the current partial path
    stack = [iter(adjacency[source])]
    steps = 0
    while stack:
        child = next(stack[-1], _EXHAUSTED)
        if child is _EXHAUSTED:
            stack.pop()
            on_path.popitem()
            continue
        steps += 1
        if steps > max_steps:
            return None
        if child in on_path:
            continue
        if child == target:
            paths.append([*on_path, target])
            if len(paths) > max_paths:
                return None
            continue
        on_path[child] = None
        stack.append(iter(adjacency[child]))
    return paths


def shortest_simple_paths(graph, source, target, weight=None):
    """Simple paths from shortest to longest, yielded lazily (Yen's
    algorithm), so callers can stop after the first few.

    Runs on the NetworkX graph (rustworkx has no lazy k-shortest simple
    paths). With a weight on a simple (non-multi) graph it uses
    `_yen_shortest_simple_paths`, which yields exactly the paths of
    ``networkx.shortest_simple_paths`` in the same order, ties included,
    several times faster on long paths.
    """
    nx_graph = unwrap_graph(graph)
    if weight is None or nx_graph.is_multigraph():
        return nx.shortest_simple_paths(nx_graph, source, target, weight=weight)
    return _yen_shortest_simple_paths(nx_graph, source, target, weight)


def _yen_shortest_simple_paths(graph, source, target, weight):
    """
    ``networkx.shortest_simple_paths(graph, source, target, weight)`` for a
    weighted simple graph, without its overhead on long paths.

    The algorithm, the order of the heaps and the tie-breaking are those of
    NetworkX 3.x (``networkx.algorithms.simple_paths``, BSD licence), so the
    same paths come out in the same order. NetworkX spends most of its time
    on long paths in two places that this version avoids:

    * it recomputes the length of every root path from scratch (one weight
      call per edge, so quadratic in the path length per candidate); here the
      edge weights of the previous path are computed once and a root length
      is ``sum`` of a slice of them (the same floats added in the same order,
      so the same value);
    * its bidirectional Dijkstra copies the path to a node at every
      relaxation; here it keeps predecessors and builds the path at the end.

    The weights of the edges around a node are computed once per call of this
    function, the first time the node is expanded. As in NetworkX, errors
    (missing node, no path) are raised when the first path is asked for.
    """
    if source not in graph:
        raise NodeNotFound(f"source node {source} not in graph")
    if target not in graph:
        raise NodeNotFound(f"target node {target} not in graph")
    if callable(weight):
        weight_of = weight
    else:

        def weight_of(_u, _v, data):
            return data.get(weight, 1)

    directed = graph.is_directed()
    succ_adj = graph.succ if directed else graph.adj
    pred_adj = graph.pred if directed else graph.adj
    succ_cache = {}
    pred_cache = {}

    def successors(v):
        edges = succ_cache.get(v)
        if edges is None:
            edges = [(w, weight_of(v, w, d)) for w, d in succ_adj[v].items()]
            succ_cache[v] = edges
        return edges

    def predecessors(v):
        # Backward search: the weight of the edge (w, v), as NetworkX asks it.
        edges = pred_cache.get(v)
        if edges is None:
            edges = [(w, weight_of(w, v, d)) for w, d in pred_adj[v].items()]
            pred_cache[v] = edges
        return edges

    def spur_path(spur_source, ignore_nodes, ignore_edges):
        return _bidirectional_dijkstra(
            spur_source,
            target,
            successors,
            predecessors,
            directed,
            ignore_nodes,
            ignore_edges,
        )

    yielded = []
    candidates = []  # heap of (cost, counter, path), as NetworkX's PathBuffer
    in_candidates = set()
    counter = itertools.count()

    def push(cost, path):
        key = tuple(path)
        if key not in in_candidates:
            heapq.heappush(candidates, (cost, next(counter), path))
            in_candidates.add(key)

    prev_path = None
    while True:
        if not prev_path:
            length, path = spur_path(source, None, None)
            push(length, path)
        else:
            ignore_nodes = set()
            ignore_edges = set()
            edge_weights = [
                weight_of(u, v, graph[u][v]) for u, v in zip(prev_path, prev_path[1:])
            ]
            # The yielded paths that start with the current root path.
            sharing_root = yielded
            for i in range(1, len(prev_path)):
                root = prev_path[:i]
                root_length = sum(edge_weights[: i - 1])
                node = prev_path[i - 1]
                sharing_root = [
                    p for p in sharing_root if len(p) > i and p[i - 1] == node
                ]
                for p in sharing_root:
                    ignore_edges.add((p[i - 1], p[i]))
                try:
                    length, spur = spur_path(root[-1], ignore_nodes, ignore_edges)
                except NoPath:
                    pass
                else:
                    push(root_length + length, root[:-1] + spur)
                ignore_nodes.add(root[-1])
        if not candidates:
            return
        _, _, path = heapq.heappop(candidates)
        in_candidates.remove(tuple(path))
        yield path
        yielded.append(path)
        prev_path = path


def _bidirectional_dijkstra(
    source, target, successors, predecessors, directed, ignore_nodes, ignore_edges
):
    """
    ``networkx.algorithms.simple_paths._bidirectional_dijkstra`` (NetworkX
    3.x, BSD licence) on precomputed edge weights, with predecessors instead
    of a copied path per node; same expansion order, same result.
    """
    if ignore_nodes and (source in ignore_nodes or target in ignore_nodes):
        raise NoPath(f"No path between {source} and {target}.")
    if source == target:
        return (0, [source])

    dists = ({}, {})
    preds = ({source: None}, {target: None})
    seen = ({source: 0}, {target: 0})
    fringe = ([], [])
    count = itertools.count()
    heapq.heappush(fringe[0], (0, next(count), source))
    heapq.heappush(fringe[1], (0, next(count), target))
    neighbours = (successors, predecessors)
    # The best path found so far, as (meeting node, its forward predecessor,
    # its backward predecessor): those predecessors are settled, so the
    # chains behind them no longer change.
    final = None
    final_dist = None
    direction = 1
    while fringe[0] and fringe[1]:
        direction = 1 - direction
        dist, _, v = heapq.heappop(fringe[direction])
        settled = dists[direction]
        if v in settled:
            continue
        settled[v] = dist
        if v in dists[1 - direction]:
            return final_dist, _join_bidirectional_path(final, preds)
        seen_here = seen[direction]
        seen_there = seen[1 - direction]
        preds_here = preds[direction]
        for w, edge_weight in neighbours[direction](v):
            if ignore_nodes and w in ignore_nodes:
                continue
            if ignore_edges:
                if directed:
                    edge = (v, w) if direction == 0 else (w, v)
                    if edge in ignore_edges:
                        continue
                elif (v, w) in ignore_edges or (w, v) in ignore_edges:
                    continue
            if edge_weight is None:
                continue
            vw_length = dist + edge_weight
            if w in settled:
                if vw_length < settled[w]:
                    raise ValueError("Contradictory paths found: negative weights?")
            elif w not in seen_here or vw_length < seen_here[w]:
                seen_here[w] = vw_length
                heapq.heappush(fringe[direction], (vw_length, next(count), w))
                preds_here[w] = v
                if w in seen_there:
                    total = seen[0][w] + seen[1][w]
                    if final is None or final_dist > total:
                        final_dist = total
                        final = (w, preds[0][w], preds[1][w])
    raise NoPath(f"No path between {source} and {target}.")


def _join_bidirectional_path(final, preds):
    if final is None:
        return []
    node, forward_pred, backward_pred = final
    forward = [node]
    while forward_pred is not None:
        forward.append(forward_pred)
        forward_pred = preds[0][forward_pred]
    forward.reverse()
    while backward_pred is not None:
        forward.append(backward_pred)
        backward_pred = preds[1][backward_pred]
    return forward


def astar_path(graph, source, target, heuristic=None, weight=None):
    if _can_use_rustworkx(graph, source, target):
        rx_graph, node_to_index, index_to_node = _rustworkx_view(graph)
        if heuristic is None:
            estimate = lambda _node: 0.0  # noqa: E731
        else:
            estimate = lambda node: float(heuristic(node, target))  # noqa: E731
        try:
            path = _call_rustworkx(
                rx.astar_shortest_path,
                rx_graph,
                node_to_index[source],
                lambda node: node == target,
                _rustworkx_cost_fn(weight),
                estimate,
            )
        except _HiddenEdge:
            pass
        except rx.NoPathFound as exc:
            raise NoPath(f"Node {target} not reachable from {source}") from exc
        else:
            return [index_to_node[idx] for idx in path]
    return nx.astar_path(
        unwrap_graph(graph),
        source,
        target,
        heuristic=heuristic,
        weight=weight,
    )


__all__ = [
    "AUTO_BACKEND",
    "DEFAULT_BACKEND",
    "SUPPORTED_BACKENDS",
    "BackendGraph",
    "DiGraph",
    "Graph",
    "GraphError",
    "NoPath",
    "NodeNotFound",
    "all_simple_paths",
    "all_simple_paths_within_budget",
    "astar_path",
    "backend_name",
    "connected_components",
    "has_path",
    "is_backend_available",
    "is_forest",
    "new_graph",
    "normalize_backend_name",
    "relabel_nodes",
    "resolve_backend",
    "selfloop_edges",
    "shortest_path",
    "shortest_path_length",
    "single_source_dijkstra_path_length",
    "unwrap_graph",
    "weakly_connected_components",
]
