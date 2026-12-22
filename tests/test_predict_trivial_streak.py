"""Regression #374: a trivial stable stretch at rd=0 is not a unique prediction."""

import json
import os

import numpy as np
from shapely import from_wkt
from shapely.geometry import shape

from brdr.aligner import Aligner
from brdr.constants import PREDICTION_SCORE
from brdr.constants import STABILITY
from brdr.constants import ZERO_STREAK
from brdr.loader import DictLoader
from brdr.predictor import _drop_trivial_baseline_streak

DATA = os.path.join(os.path.dirname(__file__), "testdata", "issue_374")


def _stab(streaks, stable):
    return {
        rd: {STABILITY: rd in stable, ZERO_STREAK: streaks.get(rd)}
        for rd in [0.0, 0.1, 0.2, 0.3]
    }


def test_trivial_baseline_streak_dropped():
    rds = [0.0, 0.1, 0.2, 0.3, 0.4]
    d = _stab({0.0: (0.0, 0.1, 0.05, 2.5)}, {0.0})
    _drop_trivial_baseline_streak(rds, d)
    assert d[0.0][ZERO_STREAK] is None and d[0.0][STABILITY] is False


def test_baseline_streak_kept_when_later_plateau_exists():
    rds = [0.0, 0.1, 0.2, 0.3, 0.4]
    d = _stab({0.0: (0.0, 0.1, 0.05, 2.5), 0.2: (0.2, 0.4, 0.3, 5.0)}, {0.0, 0.2, 0.3})
    _drop_trivial_baseline_streak(rds, d)
    assert d[0.0][ZERO_STREAK] is not None


def test_baseline_streak_kept_when_longer_than_first_step():
    rds = [0.0, 0.1, 0.2, 0.3, 0.4]
    d = _stab({0.0: (0.0, 0.2, 0.1, 5.0)}, {0.0, 0.1})
    _drop_trivial_baseline_streak(rds, d)
    assert d[0.0][ZERO_STREAK] is not None


def test_issue_374_changing_geometry_has_no_prediction():
    """Wedge of 00C000 grows with rd and only completes at 3.3 m (> default range 3)."""
    with open(os.path.join(DATA, "thematic.wkt")) as f:
        thematic = from_wkt(f.read().strip())
    with open(os.path.join(DATA, "adp_reference.geojson")) as f:
        features = json.load(f)["features"]
    reference = {i: shape(ft["geometry"]) for i, ft in enumerate(features)}

    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(DictLoader({"t": thematic}))
    aligner.load_reference_data(DictLoader(reference))
    result = aligner.predict(np.arange(0, 310, 10, dtype=int) / 100)

    predicted = [
        rd
        for rd, pr in result.results["t"].items()
        if PREDICTION_SCORE in pr["properties"]
    ]
    assert 0.0 not in predicted
    assert not result.results["t"][0.0]["properties"][STABILITY]
