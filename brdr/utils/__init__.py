"""
Utilities of brdr, grouped by subject:

- `common`: process results, observations, deprecation helpers
- `features`: building, converting and writing feature collections
- `http`: downloading reference data (OGC API Features / WFS)
- `metrics`: difference metrics and stability over relevant distances

Everything public is available from ``brdr.utils`` itself, as before.
"""

from brdr.utils.common import MissingIdError
from brdr.utils.common import deep_merge
from brdr.utils.common import flatten_iter
from brdr.utils.common import polygonize_reference_data
from brdr.utils.common import build_reverse_index_wkb
from brdr.utils.common import config_fingerprint
from brdr.utils.common import is_brdr_observation
from brdr.utils.common import union_process_result
from brdr.utils.common import get_relevant_polygons_from_geom
from brdr.utils.common import urn_from_geom
from brdr.utils.common import local_timestamp
from brdr.utils.features import get_geojsons_from_process_results
from brdr.utils.features import get_geodataframe_from_process_results
from brdr.utils.features import write_featurecollection_to_geopackage
from brdr.utils.features import geojson_serializor
from brdr.utils.features import write_featurecollection_to_geojson
from brdr.utils.features import make_feature_collection
from brdr.utils.features import geojson_geometry_to_shapely
from brdr.utils.features import geojson_to_dicts
from brdr.utils.http import DEFAULT_REQUEST_TIMEOUT
from brdr.utils.http import ReferenceServiceUnavailableError
from brdr.utils.http import get_http_session
from brdr.utils.http import fetch_all_ogc_features
from brdr.utils.http import get_collection
from brdr.utils.http import get_collection_by_partition
from brdr.utils.http import deduplicate_features
from brdr.utils.metrics import coverage_ratio
from brdr.utils.metrics import determine_stability
from brdr.utils.metrics import DEFAULT_LINE_STABILITY_TOLERANCE
from brdr.utils.metrics import line_change_between_distances
from brdr.utils.metrics import line_change_series
from brdr.utils.metrics import resolve_diff_metric
from brdr.utils.metrics import get_geometry_difference_metrics_from_processresults
from brdr.utils.metrics import get_geometry_difference_metrics_from_processresult

__all__ = [
    "MissingIdError",
    "build_reverse_index_wkb",
    "config_fingerprint",
    "deep_merge",
    "flatten_iter",
    "get_relevant_polygons_from_geom",
    "is_brdr_observation",
    "polygonize_reference_data",
    "union_process_result",
    "urn_from_geom",
    "local_timestamp",
    "geojson_geometry_to_shapely",
    "geojson_serializor",
    "geojson_to_dicts",
    "get_geodataframe_from_process_results",
    "get_geojsons_from_process_results",
    "make_feature_collection",
    "write_featurecollection_to_geojson",
    "write_featurecollection_to_geopackage",
    "DEFAULT_REQUEST_TIMEOUT",
    "ReferenceServiceUnavailableError",
    "deduplicate_features",
    "fetch_all_ogc_features",
    "get_collection",
    "get_collection_by_partition",
    "get_http_session",
    "DEFAULT_LINE_STABILITY_TOLERANCE",
    "coverage_ratio",
    "determine_stability",
    "get_geometry_difference_metrics_from_processresult",
    "get_geometry_difference_metrics_from_processresults",
    "line_change_between_distances",
    "line_change_series",
    "resolve_diff_metric",
]
