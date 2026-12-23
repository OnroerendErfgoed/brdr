"""Geometry helpers of brdr, grouped by topic.

- `brdr.geometry.validity`: Validity cache and repair helpers (`ensure_valid`, `ensure_valid_output`).
- `brdr.geometry.types`: Type aliases for shapely geometries.
- `brdr.geometry.convert`: Conversions: WKT, GeoJSON, multi-geometries, CRS handling and GML responses.
- `brdr.geometry.operations`: Buffer helpers and the `safe_*` overlay operations (GEOSException fallbacks).
- `brdr.geometry.normalize`: Input normalisation: geometry families, Z/M handling, fixed precision, `LocalClipper`.
- `brdr.geometry.shapes`: Shape helpers: equality, partitions, donuts, gap filling, vertex distance, ...
- `brdr.geometry.snap`: Snapping of geometries to reference vertices (`snap_geometry_to_reference` and helpers).
"""

from brdr.geometry.validity import (
    is_valid_cached,
    ensure_valid,
    ensure_valid_output,
)

from brdr.geometry.types import (
    ShapelyGeometry,
)

from brdr.geometry.convert import (
    geodataframe_to_geojson,
    geom_from_wkt,
    geom_to_wkt,
    geojson_to_multi,
    to_multi,
    require_crs,
    to_crs,
    from_crs,
    gml_response_to_geojson,
)

from brdr.geometry.operations import (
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

from brdr.geometry.normalize import (
    normalize_geometry,
    LocalClipper,
    normalize_geometries,
    drop_fixed_precision,
)

from brdr.geometry.shapes import (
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
)

from brdr.geometry.snap import (
    snap_geometry_to_reference,
)

__all__ = [
    "is_valid_cached",
    "ensure_valid",
    "ensure_valid_output",
    "ShapelyGeometry",
    "geodataframe_to_geojson",
    "geom_from_wkt",
    "geom_to_wkt",
    "geojson_to_multi",
    "to_multi",
    "require_crs",
    "to_crs",
    "from_crs",
    "gml_response_to_geojson",
    "buffer_neg_pos",
    "buffer_neg",
    "buffer_pos",
    "safe_union",
    "safe_equals",
    "safe_intersection",
    "safe_intersects",
    "safe_unary_union",
    "safe_difference",
    "safe_symmetric_difference",
    "normalize_geometry",
    "LocalClipper",
    "normalize_geometries",
    "drop_fixed_precision",
    "geometric_equality",
    "closest_line",
    "create_donut",
    "features_by_geometric_operation",
    "get_partitions",
    "get_shape_index",
    "fill_and_remove_gaps",
    "get_bbox",
    "extract_points_lines_from_geometry",
    "multilinestring_multipoint_from_reference_intersection",
    "total_vertex_distance",
    "snap_geometry_to_reference",
]
