"""I/O helpers for the brdr CLI: parsing simple flag values and writing the
GeoJSON FeatureCollection(s) coming out of `brdr.ops.AlignmentRun` to disk."""

from __future__ import annotations

import os
from enum import Enum
from typing import Any
from typing import Dict
from typing import List
from typing import Optional


class OutputFormat(str, Enum):
    geojson = "geojson"
    gpkg = "gpkg"


def parse_relevant_distances(raw: str) -> List[float]:
    """Parses a comma-separated CLI value (e.g. "0,1,2.5") into a list of floats."""

    values = []
    for chunk in raw.split(","):
        chunk = chunk.strip()
        if not chunk:
            continue
        try:
            values.append(float(chunk))
        except ValueError as exc:
            raise ValueError(
                f"Invalid relevant distance {chunk!r}; expected a number."
            ) from exc
    if not values:
        raise ValueError("At least one relevant distance is required.")
    return values


def parse_id_list(raw: Optional[str]) -> Optional[List[str]]:
    """Parses a comma-separated CLI value (e.g. "t1,t2") into a list of ids,
    or None if `raw` is None/empty (meaning: process every loaded feature)."""

    if not raw:
        return None
    ids = [chunk.strip() for chunk in raw.split(",") if chunk.strip()]
    return ids or None


def write_geojson_outputs(
    output_dir: str, prefix: str, feature_collections: Dict[str, Any]
) -> List[str]:
    """Writes one ``{prefix}_{name}.geojson`` file per key in
    `feature_collections` (mirroring `AlignerResult.save_results`) and returns
    the written paths."""

    from brdr.utils.features import write_featurecollection_to_geojson

    os.makedirs(output_dir, exist_ok=True)
    written = []
    for name, fc in feature_collections.items():
        file_path = os.path.join(output_dir, f"{prefix}_{name}.geojson")
        write_featurecollection_to_geojson(file_path, fc)
        written.append(file_path)
    return written


def write_gpkg_output(
    output_dir: str, prefix: str, feature_collections: Dict[str, Any]
) -> str:
    """Writes every key in `feature_collections` as a layer of one
    ``{prefix}.gpkg`` file and returns the written path."""

    from brdr.utils.features import write_featurecollection_to_geopackage

    os.makedirs(output_dir, exist_ok=True)
    file_path = os.path.join(output_dir, f"{prefix}.gpkg")
    for name, fc in feature_collections.items():
        write_featurecollection_to_geopackage(file_path, fc, layer_name=name)
    return file_path
