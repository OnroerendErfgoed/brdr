"""Deprecated import path: use the modules of `brdr.geometry` instead.

Temporary facade (#499): every name that `brdr.geometry_utils` ever exported is
still importable from here. It will emit a `DeprecationWarning` and be removed in a
later release.
"""

from brdr.geometry.validity import (  # noqa: F401
    _VALIDITY_CACHE,
    _forget_validity,
    _remember_validity,
    is_valid_cached,
    _valid_result,
    ensure_valid,
    ensure_valid_output,
)

from brdr.geometry.types import (  # noqa: F401
    ShapelyGeometry,
)

from brdr.geometry.convert import (  # noqa: F401
    geodataframe_to_geojson,
    geom_from_wkt,
    geom_to_wkt,
    geojson_to_multi,
    _iter_collection_members,
    _TO_MULTI_TYPES,
    to_multi,
    require_crs,
    to_crs,
    from_crs,
    gml_response_to_geojson,
)

from brdr.geometry.operations import (  # noqa: F401
    buffer_neg_pos,
    buffer_neg,
    buffer_pos,
    safe_union,
    safe_equals,
    safe_intersection,
    safe_intersects,
    safe_unary_union,
    safe_difference,
    safe_symmetric_difference,
)

from brdr.geometry.normalize import (  # noqa: F401
    _geometry_family,
    _iter_geometry_parts,
    _filter_geometry_families,
    _restore_geometry_family,
    _has_z_or_m,
    _warn_zm_dropped,
    _export_running,
    _outermost_export,
    _check_export_zm,
    _warns_zm_dropped,
    normalize_geometry,
    LocalClipper,
    _SINGLE_FAMILY_TYPE_IDS,
    normalize_geometries,
    drop_fixed_precision,
)

from brdr.geometry.shapes import (  # noqa: F401
    _grid_bounds,
    geometric_equality,
    closest_line,
    create_donut,
    features_by_geometric_operation,
    get_partitions,
    get_shape_index,
    fill_and_remove_gaps,
    get_bbox,
    extract_points_lines_from_geometry,
    multilinestring_multipoint_from_reference_intersection,
    total_vertex_distance,
    _sum_in_order,
)

from brdr.geometry.snap import (  # noqa: F401
    snap_geometry_to_reference,
    _refine_multiline_near_reference_vertices,
    _refine_multipolygon_near_reference_vertices,
    _refine_line_near_reference_vertices,
    _snap_point_to_reference,
    _snap_line_to_reference,
    _snap_polygon_to_reference,
    _get_ref_objects,
    _SNAP_BUFFER_MITRE_LIMIT,
    _SNAP_EDGE_MARGIN,
    _buffer_parts_near,
    _get_snapped_coordinates,
    _point_distance,
    _NearestOnLines,
    _as_coord_tuple,
    _angle_between_vectors_degrees,
    _vertex_angle_degrees,
    _get_reference_vertex_priority_sets,
    _get_sublinestring_coordinates,
    _closest_line_fast,
    _get_line_substring,
    _get_snapped_point,
    _snapped_point_by_snapstrategy,
)

# Names that were importable from this module only because it imported them.
from brdr.constants import DEFAULT_ANGLE_THRESHOLD_DEGREES  # noqa: E402,F401
from brdr.enums import SnapStrategy  # noqa: E402,F401
from brdr.logger import LOGGER, get_logger, report  # noqa: E402,F401

log = get_logger(__name__)
