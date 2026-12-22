"""Helpers that place thematic test data on top of the mocked GRB reference data.

The mocked GRB response (``grb_responses.grb_response``, 14 parcels) lies around
x=171300-171980, y=171330-172180 (EPSG:31370), while the recorded thematic data
(mercator responses, input data) lie elsewhere. Aligning those against the mock
would align against nothing (#430), so tests move them next to the mock parcels.
"""

from copy import deepcopy

from shapely.affinity import translate
from shapely.geometry import mapping, shape

# Centre of the cluster of small parcels in the mocked GRB response.
GRB_MOCK_CENTER = (171800.0, 171830.0)
# Number of features in ``grb_responses.grb_response``.
GRB_MOCK_FEATURE_COUNT = 14


def move_to_grb_mock(geometry):
    """Translate ``geometry`` so that its centroid lies in the mocked GRB parcels."""
    centroid = geometry.centroid
    return translate(
        geometry, GRB_MOCK_CENTER[0] - centroid.x, GRB_MOCK_CENTER[1] - centroid.y
    )


def overlapping_feature_collection(feature_collection):
    """Return a deep copy of a GeoJSON FeatureCollection moved onto the GRB mock.

    Each feature is translated by the offset that puts the centroid of the first
    feature at the centre of the mocked parcels, so the relative layout is kept.
    """
    result = deepcopy(feature_collection)
    first = shape(result["features"][0]["geometry"]).centroid
    dx = GRB_MOCK_CENTER[0] - first.x
    dy = GRB_MOCK_CENTER[1] - first.y
    for feature in result["features"]:
        feature["geometry"] = mapping(translate(shape(feature["geometry"]), dx, dy))
    return result
