import copy
import json
from typing import Any, Dict

import topojson
from shapely import make_valid, LineString, Point, STRtree
from shapely.geometry import GeometryCollection, MultiPolygon
from shapely.geometry.base import BaseGeometry

from brdr.logger import get_logger
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import ProcessRemark
from brdr.geometry.operations import (
    safe_unary_union,
    safe_difference,
    safe_intersection,
)
from brdr.graph.paths import longest_linestring_from_multilinestring
from brdr.typings import ProcessResult
from brdr.utils.features import geojson_geometry_to_shapely
from brdr.utils.common import union_process_result

log = get_logger(__name__)


def _dissolve_topo(
    thematic_id,
    process_results,
    input_geometry,
    thematic_geometries_to_process: Dict[Any, BaseGeometry],
    topo_thematic,
    relevant_distance,
    node_positions=None,
) -> ProcessResult:
    """
    Dissolves a processed dictionary of LineStrings (Arcs) into a geometry collection
    of the original features based on TopoJSON.

    The function modifies the arcs in the provided TopoJSON object based on the
    processed geometries process results and then converts the resulting TopoJSON
    feature back into a Shapely geometry. It also calculates the symmetric
    difference between the resulting geometry and the input geometry.

    Args:
        thematic_id (str): The ID of the thematic object to dissolve in the TopoJSON.
        process_results (dict): A dictionary where keys are arc IDs and values contain
                            the processed result geometry (LineString or MultiLineString)
                            under the key relevant_distance -> "result".
        input_geometry (shapely.Geometry): The original input geometry for comparison.
        thematic_geometries_to_process (dict): A dictionary mapping arc IDs to their
                                         original Shapely LineString geometries.
        topo_thematic (TopoJSON object): The TopoJSON object containing the
                                         geometries and arcs to be processed.
        relevant_distance (float): The specific distance key used to retrieve the
                                   result from process_results.
        node_positions (dict, optional): Mapping of an original node (x, y) (the
                                   first or last coordinate of an arc) to its
                                   aligned position. The ends of every arc
                                   (aligned or fallback) are set to the aligned
                                   position of their node, so arcs that meet at
                                   a node end at the same point (#420).

    Returns:
        dict: A dictionary containing the resulting dissolved geometry and
              the various difference calculations:
              - "result": The dissolved Shapely geometry.
              - "result_diff": The symmetric difference (union of diff_plus and diff_min).
              - "result_diff_plus": Difference (result - input_geometry).
              - "result_diff_min": Difference (input_geometry - result).
              - "result_relevant_intersection": Empty GeometryCollection (placeholder).
              - "result_relevant_diff": Empty GeometryCollection (placeholder).
              - "properties": Dictionary for additional properties, including remarks.

    Notes:
        A shared arc is aligned once and the same line is used by every
        feature that uses the arc, so neighbours stay consistent along it.
        When the aligned arc is a MultiLineString, only its longest line is
        used. When there is no usable line (empty, or not a line), the
        original arc is kept and the result gets the remark
        ``ProcessRemark.TOPOLOGY_ARC_ORIGINAL_RETURNED``. An arc that was
        aligned but reverted to keep the topology valid (``"reverted"`` in its
        process result) gets
        ``ProcessRemark.TOPOLOGY_ARC_REVERTED_TO_KEEP_TOPOLOGY`` instead. Each arc is aligned
        on its own, but the ends of arcs that meet at a node are set to one
        position per node (``node_positions``). Spikes and zero-area slivers
        in the stitched polygon are removed afterwards (#421).
    """

    # Work on a small TopoJSON object with only this feature and the arcs it
    # uses (renumbered), instead of a deep copy of the topology of all
    # features: that copy (and the one `to_geojson` makes) grew with the
    # number of features, for every feature and relevant distance.
    topo, arc_index = _single_feature_topo(topo_thematic, thematic_id)
    # Remarks for the feature (e.g. an arc that kept its original geometry)
    remarks = []

    # The original geometry list was modified in place, so the loop structure is adjusted:
    if not topo.output["objects"]["data"]["geometries"]:
        # Handle case where thematic_id is not found, although the original code implies it should be present.
        pass

    # Process each arc and update the TopoJSON arcs list
    for obj in topo.output["objects"]["data"]["geometries"]:
        # Only process the target thematic object (only one should remain in the list)
        if obj["id"] != thematic_id:
            continue

        for arc_id in process_results.keys():
            if process_results[arc_id][relevant_distance].get("reverted"):
                # Aligned, but returned to the original arc to keep the
                # topology valid (not an alignment failure)
                if ProcessRemark.TOPOLOGY_ARC_REVERTED_TO_KEEP_TOPOLOGY not in remarks:
                    remarks.append(ProcessRemark.TOPOLOGY_ARC_REVERTED_TO_KEEP_TOPOLOGY)
                new_arc = [
                    list(coord)
                    for coord in thematic_geometries_to_process[arc_id].coords
                ]
                new_arc = _snap_arc_ends(
                    new_arc, thematic_geometries_to_process[arc_id], node_positions
                )
                if arc_id in arc_index:
                    topo.output["arcs"][arc_index[arc_id]] = new_arc
                continue
            try:
                # Get the processed line geometry
                result_line = process_results[arc_id][relevant_distance]["result"]

                # Extract the longest linestring if the result is a MultiLineString
                linestring = longest_linestring_from_multilinestring(result_line)

                if (
                    linestring is None
                    or linestring.is_empty
                    or linestring.geom_type not in ("LineString", "LinearRing")
                ):
                    # No usable line (still a MultiLineString, or empty or
                    # another type): keep the original arc
                    raise TypeError(
                        f"Processed result is not a LineString: {linestring}"
                    )

                # Convert the coordinates of the resulting linestring into the TopoJSON arc format
                new_arc = [list(coord) for coord in linestring.coords]

            except (KeyError, TypeError, ValueError, AttributeError):
                # If processing failed (e.g., TypeError or KeyError), use the original arc geometry
                log.debug(
                    "Falling back to original arc %s while dissolving thematic_id=%s",
                    arc_id,
                    thematic_id,
                )
                if ProcessRemark.TOPOLOGY_ARC_ORIGINAL_RETURNED not in remarks:
                    remarks.append(ProcessRemark.TOPOLOGY_ARC_ORIGINAL_RETURNED)
                linestring = thematic_geometries_to_process[arc_id]
                # Convert the coordinates of the original linestring into the TopoJSON arc format
                old_arc = [list(coord) for coord in linestring.coords]
                new_arc = old_arc

            new_arc = _snap_arc_ends(
                new_arc, thematic_geometries_to_process[arc_id], node_positions
            )

            # Update the arc in the TopoJSON object (an arc the feature does
            # not use does not change its geometry)
            if arc_id in arc_index:
                topo.output["arcs"][arc_index[arc_id]] = new_arc

    # Convert the modified TopoJSON object to GeoJSON string
    topo_geojson = topo.to_geojson()
    # Parse the GeoJSON string into a Python dictionary
    topo_geojson = json.loads(topo_geojson)
    result = GeometryCollection()

    # Extract the dissolved geometry corresponding to the thematic_id
    for feature in topo_geojson["features"]:
        if feature["id"] == thematic_id:
            # Convert the GeoJSON geometry structure to a Shapely geometry
            result = geojson_geometry_to_shapely(feature["geometry"])
            break  # Found the geometry, exit the loop

    result = _remove_spikes(result, input_geometry)

    # Calculate differences between the result and the input geometry
    # Difference (result - input_geometry)
    result_diff_plus = make_valid(safe_difference(result, input_geometry))
    # Difference (input_geometry - result)
    result_diff_min = make_valid(safe_difference(input_geometry, result))
    # Symmetric difference (union of the two differences)
    result_diff = safe_unary_union([result_diff_plus, result_diff_min])

    # Construct the final result dictionary
    process_result: ProcessResult = {
        "result": result,
        "result_diff": result_diff,
        "result_diff_plus": result_diff_plus,
        "result_diff_min": result_diff_min,
        "result_relevant_intersection": GeometryCollection(),  # Placeholder
        "result_relevant_diff": GeometryCollection(),  # Placeholder
        "properties": {REMARK_FIELD_NAME: remarks},
    }

    return union_process_result(process_result)


def _node_key(coord):
    return (float(coord[0]), float(coord[1]))


def _snap_arc_ends(arc, original_arc, node_positions):
    """
    ``arc`` (list of coordinates) with its first and last coordinate set to the
    aligned position of the node at the start / end of ``original_arc``.
    """
    if not node_positions or len(arc) < 2:
        return arc
    arc = list(arc)
    start = node_positions.get(_node_key(original_arc.coords[0]))
    end = node_positions.get(_node_key(original_arc.coords[-1]))
    if start is not None:
        arc[0] = list(start)
    if end is not None:
        arc[-1] = list(end)
    return arc


def _resolve_node(node, reference, relevant_distance):
    """
    The aligned position of a topology node: one position per node, independent
    of the arcs that meet there.

    The nearest reference vertex within ``relevant_distance``; else the nearest
    point on a reference boundary within ``relevant_distance``; else the node
    itself.
    """
    point = Point(node)
    near = reference.tree.query(point.buffer(relevant_distance))
    best_vertex, best_vertex_d = None, None
    best_line, best_line_d = None, None
    geoms = [reference.tree.geometries[i] for i in near]
    for geom in geoms:
        boundary = geom.boundary if geom.geom_type.endswith("Polygon") else geom
        d = boundary.distance(point)
        if d <= relevant_distance and (best_line_d is None or d < best_line_d):
            best_line_d = d
            best_line = boundary.interpolate(boundary.project(point))
        for part in getattr(boundary, "geoms", [boundary]):
            for coord in getattr(part, "coords", []):
                dv = point.distance(Point(coord))
                if dv <= relevant_distance and (
                    best_vertex_d is None or dv < best_vertex_d
                ):
                    best_vertex_d, best_vertex = dv, coord
    if best_vertex is not None:
        return (float(best_vertex[0]), float(best_vertex[1]))
    if best_line is not None:
        return (best_line.x, best_line.y)
    return _node_key(node)


def _aligned_line(process_result, original_arc, node_positions):
    """
    The aligned line of an arc with its ends set to the node positions, or None
    when the process result holds no usable line.
    """
    try:
        line = longest_linestring_from_multilinestring(process_result["result"])
    except (KeyError, TypeError, ValueError, AttributeError):
        return None
    if (
        line is None
        or line.is_empty
        or line.geom_type not in ("LineString", "LinearRing")
    ):
        return None
    coords = _snap_arc_ends(
        [list(c) for c in line.coords], original_arc, node_positions
    )
    if len(coords) < 2:
        return None
    return LineString(coords)


def _original_line(original_arc, node_positions):
    return LineString(
        _snap_arc_ends(
            [list(c) for c in original_arc.coords], original_arc, node_positions
        )
    )


def _resolve_crossing_arcs(process_results, original_arcs, node_positions):
    """
    Replace aligned arcs that cross another aligned arc by their original arc.

    Two aligned arcs may only meet at their ends. An arc that crosses another
    one would give gaps, overlaps or bow-tie polygons. Such arcs are replaced by
    the original arc (with the ends at the node positions), one at a time, until
    no crossing between aligned arcs is left. Zero-width overlaps (arcs that run along the
    same reference line) are not crossings: they are removed from the polygons
    by ``_remove_spikes``.

    Returns
    -------
    dict
        ``{arc_id: process_result}``; for an arc that keeps its original
        geometry the result is ``None``; an arc that was aligned but is
        reverted because it crosses another arc also has ``"reverted": True``
        (``ProcessRemark.TOPOLOGY_ARC_REVERTED_TO_KEEP_TOPOLOGY``).
    """
    lines = {}
    reverted = set()
    unaligned = set()
    for key, original in original_arcs.items():
        line = _aligned_line(process_results[key], original, node_positions)
        if line is None:
            reverted.add(key)
            unaligned.add(key)
            line = _original_line(original, node_positions)
        lines[key] = line
    keys = list(lines)
    # A pair is only tested again after one of its lines changed (#486)
    version = dict.fromkeys(keys, 0)
    crossing = {}
    while True:
        tree = STRtree([lines[k] for k in keys])
        candidates = None
        for key in keys:
            for j in tree.query(lines[key]):
                other = keys[j]
                if other <= key:
                    continue
                pair = (key, other, version[key], version[other])
                if pair not in crossing:
                    crossing[pair] = _arcs_cross(lines[key], lines[other])
                if not crossing[pair]:
                    continue
                candidates = [k for k in (key, other) if k not in reverted]
                if candidates:
                    break
            if candidates:
                break
        if not candidates:
            break
        # Revert the arc that moved furthest from its original: it is the
        # least reliable one; the other arc may then be fine.
        bad = max(
            candidates,
            key=lambda k: lines[k].hausdorff_distance(original_arcs[k]),
        )
        reverted.add(bad)
        version[bad] += 1
        lines[bad] = _original_line(original_arcs[bad], node_positions)
    arcs = {}
    for key in keys:
        if key not in reverted:
            arcs[key] = {"result": lines[key]}
        elif key in unaligned:
            arcs[key] = {"result": None}
        else:
            arcs[key] = {"result": None, "reverted": True}
    return arcs


def _arcs_cross(line_a, line_b):
    """True when two lines cross in a point that is not a shared end."""
    if not line_a.crosses(line_b):
        return False
    ends = {
        _node_key(c)
        for line in (line_a, line_b)
        for c in (line.coords[0], line.coords[-1])
    }
    inter = line_a.intersection(line_b)
    for part in getattr(inter, "geoms", [inter]):
        if part.geom_type == "Point" and _node_key(part.coords[0]) not in ends:
            return True
    return False


def _find_topology_problem(results, features, tolerance=1e-6):
    """
    The first problem in the reconstructed features: a result that is not a
    valid (Multi)Polygon for a polygonal input, or two results that overlap.

    Returns
    -------
    tuple or None
        ``(ids of the features involved, geometry of the problem)``, or None.
    """
    ids = list(results)
    for key in ids:
        geom = results[key]["result"]
        if features[key].geometry.geom_type.endswith("Polygon") and (
            geom.geom_type not in ("Polygon", "MultiPolygon") or not geom.is_valid
        ):
            return [key], geom
    tree = STRtree([results[key]["result"] for key in ids])
    for i, key in enumerate(ids):
        geom = results[key]["result"]
        for j in tree.query(geom):
            if j <= i:
                continue
            other = results[ids[j]]["result"]
            overlap = safe_intersection(geom, other)
            if overlap.area > tolerance:
                return [key, ids[j]], overlap
    return None


class _TopologyProblemFinder:
    """
    Incremental version of `_find_topology_problem`: finds the same (first)
    problem, but after a few results changed (`update`) only those results are
    checked again, not every pair of results (#486).

    ``results`` is the live ``{id: process_result}`` dict, changed in place by
    the caller; call `update` with the ids that changed before `first`.
    """

    def __init__(self, results, features, tolerance=1e-6):
        self._results = results
        self._features = features
        self._tolerance = tolerance
        self._ids = list(results)
        self._index = {key: i for i, key in enumerate(self._ids)}
        self._invalid = set()
        # {(i, j): overlap geometry} with i < j
        self._overlaps = {}
        # Per feature: the partners it overlaps
        self._partners = {i: set() for i in range(len(self._ids))}
        self._tree = None
        self._dirty = set()
        self._rebuild_tree()
        self._check(range(len(self._ids)))

    def _geom(self, i):
        return self._results[self._ids[i]]["result"]

    def _rebuild_tree(self):
        self._tree = STRtree([self._geom(i) for i in range(len(self._ids))])
        self._dirty = set()

    def _is_invalid(self, i):
        key = self._ids[i]
        geom = self._geom(i)
        return self._features[key].geometry.geom_type.endswith("Polygon") and (
            geom.geom_type not in ("Polygon", "MultiPolygon") or not geom.is_valid
        )

    def _check(self, changed):
        """Checks the changed results against themselves and all others."""
        changed = set(changed)
        for i in changed:
            self._invalid.discard(i)
            for j in self._partners[i]:
                self._partners[j].discard(i)
                self._overlaps.pop((min(i, j), max(i, j)), None)
            self._partners[i] = set()
            if self._is_invalid(i):
                self._invalid.add(i)
        for i in changed:
            geom = self._geom(i)
            # The tree is stale for results that changed after it was built:
            # those are checked directly.
            candidates = {j for j in self._tree.query(geom)} - self._dirty
            candidates |= self._dirty | changed
            for j in candidates:
                if j == i or (j in changed and j < i):
                    continue
                a, b = min(i, j), max(i, j)
                if (a, b) in self._overlaps:
                    continue
                overlap = safe_intersection(self._geom(a), self._geom(b))
                if overlap.area > self._tolerance:
                    self._overlaps[(a, b)] = overlap
                    self._partners[a].add(b)
                    self._partners[b].add(a)

    def update(self, keys):
        """Checks the results of ``keys`` again after they changed."""
        changed = {self._index[key] for key in keys}
        self._dirty |= changed
        # Keep the number of directly checked results small
        if len(self._dirty) > max(32, len(self._ids) // 8):
            self._rebuild_tree()
        self._check(changed)

    def first(self):
        """Same as `_find_topology_problem`: ``(ids involved, geometry)`` or None."""
        if self._invalid:
            i = min(self._invalid)
            return [self._ids[i]], self._geom(i)
        if self._overlaps:
            i = min(a for a, _ in self._overlaps)
            partners = {b for a, b in self._overlaps if a == i}
            if len(partners) == 1:
                j = partners.pop()
            else:
                # `_find_topology_problem` takes the first partner in the
                # order of a tree over the current results; do the same
                # (cheap: only the tree is rebuilt, no intersections).
                if self._dirty:
                    self._rebuild_tree()
                j = next(j for j in self._tree.query(self._geom(i)) if j in partners)
            return [self._ids[i], self._ids[j]], self._overlaps[(i, j)]
        return None


def _remove_spikes(result, input_geometry):
    """
    For a polygonal input: make an invalid or non-polygonal result
    (polygon + dangling lines, zero-width spikes) a valid (Multi)Polygon and
    drop zero-area slivers. The area of the polygonal part does not change.
    """
    if input_geometry.is_empty or not input_geometry.geom_type.endswith("Polygon"):
        return result
    if result.geom_type == "Polygon" and result.is_valid:
        return result
    fixed = result if result.is_valid else make_valid(result)
    polygons = [
        g
        for g in getattr(fixed, "geoms", [fixed])
        if g.geom_type == "Polygon" and not g.is_empty
    ]
    # Nested collections from make_valid
    flat = []
    for g in getattr(fixed, "geoms", [fixed]):
        if g.geom_type == "MultiPolygon":
            flat.extend(g.geoms)
        elif g.geom_type == "GeometryCollection":
            flat.extend(
                x for x in g.geoms if x.geom_type == "Polygon" and not x.is_empty
            )
    polygons = polygons + flat
    if not polygons:
        return result
    biggest = max(p.area for p in polygons)
    keep = [p for p in polygons if p.area > max(1e-9, biggest * 1e-9)]
    if len(keep) == 1:
        return keep[0]
    return MultiPolygon(keep)


def _arc_indices(arcs):
    """All arc indices in a (nested) TopoJSON ``arcs`` structure."""
    if isinstance(arcs, list):
        for item in arcs:
            yield from _arc_indices(item)
    elif arcs is not None:
        yield arcs if arcs >= 0 else ~arcs


def _renumber_arcs(arcs, arc_index):
    """``arcs`` with every index renumbered (``~i`` stays reversed)."""
    if isinstance(arcs, list):
        return [_renumber_arcs(item, arc_index) for item in arcs]
    if arcs is None:
        return arcs
    return arc_index[arcs] if arcs >= 0 else ~arc_index[~arcs]


def _single_feature_topo(topo_thematic, thematic_id):
    """
    A shallow copy of ``topo_thematic`` holding only the geometries with
    ``thematic_id`` and the arcs they use.

    Returns the copy and the mapping original arc index -> index in the copy.
    The copy shares the arc coordinate lists with the original; replace
    entries of ``copy.output["arcs"]``, do not change them in place.
    """
    output = topo_thematic.output
    data = output["objects"]["data"]
    geometries = [
        copy.deepcopy(obj) for obj in data["geometries"] if obj["id"] == thematic_id
    ]
    used = sorted({i for obj in geometries for i in _arc_indices(obj.get("arcs"))})
    arc_index = {old: new for new, old in enumerate(used)}
    for obj in geometries:
        if "arcs" in obj:
            obj["arcs"] = _renumber_arcs(obj["arcs"], arc_index)
    single_output = dict(output)
    single_output["objects"] = dict(output["objects"])
    single_output["objects"]["data"] = dict(data, geometries=geometries)
    single_output["arcs"] = [output["arcs"][i] for i in used]
    topo = copy.copy(topo_thematic)
    topo.output = single_output
    return topo, arc_index


def _generate_topo(thematic_data):
    """
    Converts a dictionary of named Shapely geometries into a dictionary of
    LineStrings (Arcs) based on the generated TopoJSON structure.

    This process is essential for breaking down complex geometries into a
    shared set of simple edges (arcs) for further topological processing.

    Args:
        thematic_geometries_to_process (dict): A dictionary where keys are object IDs
                                         (e.g., thematic IDs) and values are
                                         Shapely geometries (e.g., Polygon, LineString).

    Returns:
        tuple: A tuple containing:
               - thematic_geometries_to_process (dict): A new dictionary where keys are
                 integer arc IDs and values are the corresponding Shapely LineStrings (Arcs).
               - topo_thematic (TopoJSON object): The generated TopoJSON object.
    """
    # Note: The original code commented out the deepcopy, suggesting it might
    # not be necessary if the input dictionary is intended to be overwritten
    # with arc geometries.

    # Generate the TopoJSON structure from the input geometries.
    # prequantize=False is used to prevent coordinate quantization.
    thematic_geometries: Dict[Any, BaseGeometry] = {}
    for key, feat in thematic_data.features.items():
        thematic_geometries[key] = feat.geometry
    topo_thematic = topojson.Topology(thematic_geometries, prequantize=False)

    log.debug("Generated topology with %s arcs", len(topo_thematic.output["arcs"]))

    arc_id = 0
    arc_dict = {}

    # Iterate through the generated arcs in the TopoJSON object
    for arc in topo_thematic.output["arcs"]:
        # Each arc is a list of coordinates; convert it into a Shapely LineString geometry
        linestring = LineString(arc)

        # Store the LineString in a dictionary, keyed by a sequential arc ID
        arc_dict[arc_id] = linestring
        arc_id = arc_id + 1

    # Replace the input dictionary with the new dictionary of arcs
    thematic_geometries_to_process = arc_dict

    # Return the dictionary of arcs and the TopoJSON object
    return thematic_geometries_to_process, topo_thematic


def _topojson_id_to_arcs(topojson):
    """
    Builds a dictionary mapping original feature IDs to their list of arc indices
    from a TopoJSON topology object.

    This function extracts the essential topological structure (how features are
    constructed from arcs) directly from the TopoJSON data.

    Args:
        topojson (TopoJSON object): The TopoJSON topology object, likely
                                    containing the structure under a '.output' attribute.

    Returns:
        dict: A dictionary where keys are the original feature IDs (as strings)
              and values are the list of arcs indices (the raw 'arcs' structure
              from the TopoJSON geometry).
    """
    dict_id_arcs = {}

    # Access the core data structure of the TopoJSON object
    topojson_data = topojson.output

    # TopoJSON features are contained under the "objects" key
    if "objects" not in topojson_data:
        log.error("TopoJSON data does not contain an 'objects' section.")
        return dict_id_arcs

    # Iterate over all named geometry collections in 'objects' (e.g., 'data')
    for _object_name, geo_collection in topojson_data["objects"].items():
        if "geometries" in geo_collection:
            # Iterate over each individual geometry feature within the collection
            for geometry in geo_collection["geometries"]:
                # Check if the geometry has both an 'id' and an 'arcs' definition
                if "id" in geometry and "arcs" in geometry:
                    original_id = geometry["id"]
                    # The 'arcs' data defines the geometry's shape using indices
                    # into the global TopoJSON arcs array. It can be an array of
                    # indices (LineString/Polygon) or an array of arrays of indices
                    # (MultiLineString/MultiPolygon). We store the full structure.
                    arcs_data = geometry["arcs"]

                    dict_id_arcs[original_id] = arcs_data

    return dict_id_arcs
