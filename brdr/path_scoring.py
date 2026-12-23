"""
Scoring of candidate paths in the network processors (issue #335).

The Network, DirectedNetwork and Anchor processors search the reference
network for candidate paths between the start and the end of a line and keep
the candidate that fits the line best. "Fits best" is a *path scorer*: a
function ``scorer(candidate, original) -> float`` with two ``LineString``
arguments, that returns a number where **lower is better**. The candidate with
the lowest score wins (the first one on a tie).

The scorer is chosen by name with ``ProcessorConfig.network_path_scoring``
(a plain string, so it stays serialisable for the CLI and the MCP server):

``"distance"`` (default)
    Mean distance of the vertices of both lines to the other line
    (`brdr.geometry_utils.total_vertex_distance`): exactly the criterion of
    brdr 0.19.
``"hausdorff"``
    Hausdorff distance: the largest deviation between the two lines.
``"frechet"``
    Discrete Frechet distance: like Hausdorff, but it also respects the
    order in which the lines are followed, so a route that comes back on
    itself scores worse.
``"turning_angle"``
    Shape only: the mean absolute difference (degrees) between the headings
    of the two lines, compared at equal fractions of their length. It does not
    look at the position, so use it in a combination (see `combine_scorers`)
    when the candidates can lie far from the line.

Only the geometry is used, never attributes of the reference features, so
every strategy works for any reference source. Own strategies are added with
`register_path_scorer`. Strategies that need more than the geometry (for
example the functional road class or the form of way of OpenLR) can be
registered the same way as a closure over a lookup table; see the
documentation of the Network processors.

The scorer only *chooses* between the candidates. The candidates themselves
are still generated shortest-first by closeness to the line (see
`brdr.graph.paths.find_best_path_in_network`), so a strategy can only prefer
a path within the ``network_max_paths`` candidates.
"""

from __future__ import annotations

import math
from typing import Callable, Dict, Mapping

import numpy as np
from shapely import LineString, frechet_distance, hausdorff_distance

PathScorer = Callable[[LineString, LineString], float]

DEFAULT_PATH_SCORING = "distance"

# Number of equally spaced samples of the heading of a line in the
# turning-angle score.
_HEADING_SAMPLES = 100
# Densification of the discrete Frechet distance (fraction of the segments).
_FRECHET_DENSIFY = 0.05


def distance_score(candidate: LineString, original: LineString) -> float:
    """Mean vertex distance between the lines (the criterion of brdr 0.19)."""
    # Imported here: geometry_utils is a large module that imports a lot.
    from brdr.geometry_utils import total_vertex_distance

    return total_vertex_distance(candidate, original)


def hausdorff_score(candidate: LineString, original: LineString) -> float:
    """Hausdorff distance between the lines."""
    return float(hausdorff_distance(candidate, original))


def frechet_score(candidate: LineString, original: LineString) -> float:
    """Discrete Frechet distance between the lines (densified)."""
    return float(frechet_distance(candidate, original, densify=_FRECHET_DENSIFY))


def _headings(line: LineString, samples: int) -> np.ndarray:
    """The heading (radians) of ``line`` at ``samples`` equal fractions of its length."""
    coords = np.asarray(line.coords, dtype=float)[:, :2]
    steps = np.diff(coords, axis=0)
    lengths = np.hypot(steps[:, 0], steps[:, 1])
    keep = lengths > 0
    steps, lengths = steps[keep], lengths[keep]
    if len(lengths) == 0:
        return np.zeros(samples)
    ends = np.cumsum(lengths) / lengths.sum()
    fractions = (np.arange(samples) + 0.5) / samples
    index = np.minimum(np.searchsorted(ends, fractions, side="right"), len(ends) - 1)
    return np.arctan2(steps[index, 1], steps[index, 0])


def turning_angle_score(candidate: LineString, original: LineString) -> float:
    """
    Mean absolute heading difference (degrees) between the lines, compared at
    equal fractions of their length, both followed from start to end. The
    candidate is read in the direction in which its start is nearest to the
    start of ``original``. Independent of the position of the lines.
    """
    if candidate.is_empty or original.is_empty:
        return math.inf
    c = candidate
    start, end = original.coords[0], original.coords[-1]
    forward = math.dist(c.coords[0][:2], start[:2]) + math.dist(
        c.coords[-1][:2], end[:2]
    )
    backward = math.dist(c.coords[-1][:2], start[:2]) + math.dist(
        c.coords[0][:2], end[:2]
    )
    if backward < forward:
        c = c.reverse()
    difference = _headings(c, _HEADING_SAMPLES) - _headings(original, _HEADING_SAMPLES)
    difference = (difference + math.pi) % (2 * math.pi) - math.pi
    return float(np.degrees(np.abs(difference)).mean())


_SCORERS: Dict[str, PathScorer] = {
    DEFAULT_PATH_SCORING: distance_score,
    "hausdorff": hausdorff_score,
    "frechet": frechet_score,
    "turning_angle": turning_angle_score,
}


def available_path_scorers() -> tuple[str, ...]:
    """The names that can be given to ``ProcessorConfig.network_path_scoring``."""
    return tuple(_SCORERS)


def get_path_scorer(scoring) -> PathScorer:
    """
    The scorer for a name (None: the default), or the callable itself.

    Raises
    ------
    ValueError
        For an unknown name.
    """
    if scoring is None:
        scoring = DEFAULT_PATH_SCORING
    if callable(scoring):
        return scoring
    try:
        return _SCORERS[scoring]
    except KeyError:
        raise ValueError(
            f"Unknown path scoring '{scoring}'. Available: "
            f"{', '.join(sorted(_SCORERS))}."
        ) from None


def register_path_scorer(name: str, scorer: PathScorer, overwrite: bool = False):
    """
    Make ``scorer`` available under ``name`` for
    ``ProcessorConfig.network_path_scoring``.

    ``scorer(candidate, original)`` gets two ``LineString`` objects and returns
    a float, lower is better. Registering an existing name needs
    ``overwrite=True``.
    """
    if not name or not isinstance(name, str):
        raise ValueError("A path scorer needs a non-empty name")
    if name in _SCORERS and not overwrite:
        raise ValueError(f"Path scorer '{name}' already exists")
    _SCORERS[name] = scorer


def combine_scorers(weights: Mapping[str, float]) -> PathScorer:
    """
    A scorer that is the weighted sum of other scorers (by name), for example
    ``combine_scorers({"distance": 1.0, "turning_angle": 0.05})``. The
    scores have the units of their strategies (metres, degrees), so the
    weights also scale them to each other. Register the result with
    `register_path_scorer` to use it in a config.
    """
    parts = [(get_path_scorer(name), float(w)) for name, w in weights.items()]
    if not parts:
        raise ValueError("combine_scorers needs at least one scorer")

    def combined(candidate: LineString, original: LineString) -> float:
        return sum(w * scorer(candidate, original) for scorer, w in parts)

    return combined


__all__ = [
    "DEFAULT_PATH_SCORING",
    "PathScorer",
    "available_path_scorers",
    "combine_scorers",
    "distance_score",
    "frechet_score",
    "get_path_scorer",
    "hausdorff_score",
    "register_path_scorer",
    "turning_angle_score",
]
