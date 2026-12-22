"""
High-level operations shared by brdr's user-facing tools (CLI, MCP server).

`brdr` itself stays a plain Python library with no required dependency on this
module: ``Aligner``/``Loader``/``ProcessorConfig`` usage from Python code is
unaffected by anything in here. This module exists so the CLI (``brdr/cli``)
and the MCP server (``brdr/mcp_server``) share one implementation of "load
thematic data, load reference data, run the alignment/evaluation" instead of
each reimplementing it.

Only simple, JSON/YAML-friendly inputs are used (plain strings for data
sources, dicts for config overrides) so that non-Python callers (a CLI flag,
an MCP tool argument) never need to construct ``Loader``/``Aligner`` objects
themselves.

The reference-source registry and the `run_*` operations are deliberately
kept in lockstep with what the `brdrQ` QGIS plugin exercises (GRB
actual/fiscal, BE cadastral, NL BRK, OSM presets; `process`/`predict`/
`evaluate`; processor-class selection; the GRB "actualize to latest"
workflow) so the CLI/MCP surface does not lag behind a real-world consumer of
`brdr`.
"""

from __future__ import annotations

import dataclasses
import os
from enum import Enum
from typing import Any
from typing import Dict
from typing import Iterable
from typing import List
from typing import Optional
from typing import Tuple
from typing import Type
from typing import Union

from brdr.be.grb.constants import GRB_DEFAULT_CRS
from brdr.aligner import Aligner
from brdr.result import AlignerResult
from brdr.result import RESULT_GEOMETRY_NAMES
from brdr.configs import AlignerConfig
from brdr.configs import ProcessorConfig
from brdr.constants import EVALUATION_FIELD_NAME
from brdr.constants import METADATA_FIELD_NAME
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import AlignerResultType
from brdr.enums import DiffMetric
from brdr.enums import FullReferenceStrategy
from brdr.enums import PredictionStrategy
from brdr.enums import ProcessorID
from brdr.loader import GeoJsonFileLoader
from brdr.loader import GeoJsonLoader
from brdr.loader import GeoJsonUrlLoader
from brdr.loader import Loader
from brdr.processor import AlignerGeometryProcessor
from brdr.processor import AnchorGeometryProcessor
from brdr.processor import BaseProcessor
from brdr.processor import DieussaertGeometryProcessor
from brdr.processor import DirectedAnchorGeometryProcessor
from brdr.processor import DirectedNetworkGeometryProcessor
from brdr.processor import NetworkGeometryProcessor
from brdr.processor import SnapGeometryProcessor
from brdr.processor import TopologyProcessor
from brdr.typings import InputId

# Defaults shared by the CLI and the MCP server, so both stay in line.
DEFAULT_PARTITION = 1000
DEFAULT_GRB_TYPE = "ADP"
DEFAULT_MAX_DISTANCE_FOR_ACTUALISATION = 2.0

#: A data source: a string spec (path, URL, prefixed form) or inline GeoJSON.
Source = Union[str, Dict[str, Any]]


class UnknownThematicSourceError(ValueError):
    """Raised when a thematic-source spec cannot be resolved to a loader."""


class UnknownReferenceSourceError(ValueError):
    """Raised when a reference-source spec does not match a known prefix."""


@dataclasses.dataclass(frozen=True)
class ReferenceSourceInfo:
    """Describes one reference-source spec understood by `resolve_reference_loader`."""

    prefix: str
    description: str
    example: str
    requires_network: bool = False
    # Set when the source's web service is known to be unreliable; shown by
    # CLI `brdr sources` and MCP `list_reference_sources`.
    availability_warning: Optional[str] = None


# Registry of reference-source prefixes. Kept as a tuple (not a dict) so the
# order shown to users (CLI `brdr sources`, MCP `list_reference_sources`) is
# predictable. This mirrors every reference kind brdrQ's reference dropdown
# offers (local/GRB actual+fiscal/BE cadastral/NL BRK/OSM presets); a WFS or
# OGC API Features endpoint, or custom OSM tags, are still fully usable from
# Python (`brdr.loader`/`brdr.osm`) and can be wired up as a prefix later if
# there is real demand for it from the CLI/MCP.
REFERENCE_SOURCES: Tuple[ReferenceSourceInfo, ...] = (
    ReferenceSourceInfo(
        prefix="geojson:",
        description=(
            "Local GeoJSON file path or http(s) URL, used as-is as reference "
            "data. The `geojson:` prefix is optional for URLs."
        ),
        example="geojson:./reference.geojson",
    ),
    ReferenceSourceInfo(
        prefix="grb:",
        description=(
            "Live Flemish GRB (Grootschalig Referentiebestand) collection, by "
            "id (e.g. ADP for administrative parcels, GBG for buildings). "
            "Requires network access and crs EPSG:31370 or EPSG:3812; the "
            "spatial extent is derived from the thematic data."
        ),
        example="grb:ADP",
        requires_network=True,
    ),
    ReferenceSourceInfo(
        prefix="grb-fiscal:",
        description=(
            "Live Flemish fiscal/historic cadastral parcels (Adpf) for a given "
            "year, e.g. `grb-fiscal:2023`. Requires network access and crs "
            "EPSG:31370 or EPSG:3812."
        ),
        example="grb-fiscal:2023",
        requires_network=True,
    ),
    ReferenceSourceInfo(
        prefix="be-cadastral",
        description=(
            "Live Belgian cadastral parcels (bare prefix, no suffix needed). "
            "Requires network access."
        ),
        example="be-cadastral",
        requires_network=True,
        availability_warning=(
            "The FOD Financiën service behind this source moved in 2026 and "
            "has been intermittently unavailable since (brdr issue #372). "
            "When it cannot be reached, loading fails with a "
            "ReferenceServiceUnavailableError naming the endpoint."
        ),
    ),
    ReferenceSourceInfo(
        prefix="nl-brk:",
        description=(
            "Live Dutch BRK (kadastrale kaart) collection, by id (e.g. "
            "`perceel`). Requires network access."
        ),
        example="nl-brk:perceel",
        requires_network=True,
    ),
    ReferenceSourceInfo(
        prefix="osm:",
        description=(
            "Live OpenStreetMap features via a built-in preset: `buildings` "
            "({'building': True}), `landuse` ({'landuse': True}) or `streets` "
            "({'highway': True}). Custom tags can be passed through "
            "`reference_kwargs={'osm_tags': {...}}` from Python. Requires "
            "network access."
        ),
        example="osm:buildings",
        requires_network=True,
    ),
)

_OSM_PRESETS: Dict[str, Dict[str, Any]] = {
    "buildings": {"building": True},
    "landuse": {"landuse": True},
    "streets": {"highway": True},
}

_PROCESSOR_CLASSES: Dict[ProcessorID, Type[BaseProcessor]] = {
    ProcessorID.ALIGNER: AlignerGeometryProcessor,
    ProcessorID.DIEUSSAERT: DieussaertGeometryProcessor,
    ProcessorID.SNAP: SnapGeometryProcessor,
    ProcessorID.NETWORK: NetworkGeometryProcessor,
    ProcessorID.ANCHOR: AnchorGeometryProcessor,
    ProcessorID.TOPOLOGY: TopologyProcessor,
    ProcessorID.DIRECTED_NETWORK: DirectedNetworkGeometryProcessor,
    ProcessorID.DIRECTED_ANCHOR: DirectedAnchorGeometryProcessor,
}


def list_reference_sources() -> Tuple[ReferenceSourceInfo, ...]:
    """Returns the reference-source specs understood by `resolve_reference_loader`."""

    return REFERENCE_SOURCES


def build_processor(
    processor_id: ProcessorID = ProcessorID.ALIGNER,
    processor_config: Optional[ProcessorConfig] = None,
) -> BaseProcessor:
    """
    Builds a processor instance for a given `ProcessorID`.

    Mirrors brdrQ's processor-class dropdown (`AlignerGeometryProcessor` by
    default, or one of the Dieussaert/Snap/Network/Anchor/Topology/Directed*
    variants). All processor classes share the same
    `(config: ProcessorConfig, feedback=None)` constructor.
    """

    try:
        processor_cls = _PROCESSOR_CLASSES[processor_id]
    except KeyError as exc:
        valid = ", ".join(p.name for p in _PROCESSOR_CLASSES)
        raise ValueError(
            f"Unknown processor id {processor_id!r}. Valid options: {valid}."
        ) from exc
    return processor_cls(processor_config or ProcessorConfig())


class ProcessorChoice(str, Enum):
    """User-facing names for `brdr.enums.ProcessorID` -- the real `ProcessorID`
    values are opaque versioned ids (e.g. "2024:snap2024a"), not something a
    user (or an LLM filling in a tool call) should have to type verbatim.
    Shared by the CLI's `--processor` flag and the MCP server's tool
    arguments."""

    aligner = "aligner"
    dieussaert = "dieussaert"
    snap = "snap"
    network = "network"
    anchor = "anchor"
    topology = "topology"
    directed_network = "directed-network"
    directed_anchor = "directed-anchor"


_PROCESSOR_CHOICE_TO_ID: Dict[ProcessorChoice, ProcessorID] = {
    ProcessorChoice.aligner: ProcessorID.ALIGNER,
    ProcessorChoice.dieussaert: ProcessorID.DIEUSSAERT,
    ProcessorChoice.snap: ProcessorID.SNAP,
    ProcessorChoice.network: ProcessorID.NETWORK,
    ProcessorChoice.anchor: ProcessorID.ANCHOR,
    ProcessorChoice.topology: ProcessorID.TOPOLOGY,
    ProcessorChoice.directed_network: ProcessorID.DIRECTED_NETWORK,
    ProcessorChoice.directed_anchor: ProcessorID.DIRECTED_ANCHOR,
}


def resolve_processor_id(choice: "ProcessorChoice | str") -> ProcessorID:
    """Maps a `ProcessorChoice` (or its string value) to the real
    `brdr.enums.ProcessorID` value expected by `build_processor`."""

    if not isinstance(choice, ProcessorChoice):
        try:
            choice = ProcessorChoice(choice)
        except ValueError as exc:
            valid = ", ".join(p.value for p in ProcessorChoice)
            raise ValueError(
                f"Unknown processor {choice!r}. Valid options: {valid}."
            ) from exc
    return _PROCESSOR_CHOICE_TO_ID[choice]


def prediction_strategy_to_params(strategy: PredictionStrategy) -> Tuple[int, bool]:
    """
    Maps a `PredictionStrategy` to the `(max_predictions, multi_to_best_prediction)`
    keyword arguments taken by `Aligner.evaluate` and
    `update_featurecollection_to_actual_grb`. Mirrors brdrQ's
    `get_prediction_strategy_options`.

    - `ALL` -> `(-1, False)`: keep every candidate.
    - `BEST` -> `(1, True)`: keep only the best-scoring candidate.
    - `ORIGINAL` -> `(1, False)`: keep the original geometry when multiple
      candidates are found.
    """

    if strategy is PredictionStrategy.BEST:
        return 1, True
    if strategy is PredictionStrategy.ALL:
        return -1, False
    if strategy is PredictionStrategy.ORIGINAL:
        return 1, False
    raise ValueError(f"Unknown PredictionStrategy: {strategy!r}")


def _is_url(spec: str) -> bool:
    return spec.startswith("http://") or spec.startswith("https://")


def _lookup_enum_member(enum_cls: Any, name: str, *, label: str) -> Any:
    """Looks up `name` on `enum_cls` by member name, case-insensitively, raising
    an `UnknownReferenceSourceError` listing valid options on failure."""

    try:
        return enum_cls[name]
    except KeyError:
        pass
    lowered = name.strip().lower()
    for member in enum_cls:
        if member.name.lower() == lowered:
            return member
    valid = ", ".join(member.name for member in enum_cls)
    raise UnknownReferenceSourceError(
        f"Unknown {label} {name!r}. Valid options: {valid}."
    )


def resolve_thematic_loader(
    spec: "str | Dict[str, Any]", id_property: str = "id"
) -> Loader:
    """
    Builds a thematic `Loader` from a simple spec: a string (path/URL) or an
    inline GeoJSON `FeatureCollection` dict.

    Parameters
    ----------
    spec : str or dict
        Either a path to a local ``.geojson``/``.json`` file, or an http(s)
        URL to a GeoJSON resource (a ``geojson:`` prefix is accepted but
        optional) -- or an inline GeoJSON `FeatureCollection` dict, useful
        for callers (e.g. an MCP tool argument) that already hold the data
        in memory rather than as a file/URL.
    id_property : str, default "id"
        The GeoJSON property used as the unique feature identifier.

    Raises
    ------
    UnknownThematicSourceError
        If `spec` cannot be resolved to a supported loader.
    """

    if isinstance(spec, dict):
        return GeoJsonLoader(data=spec, id_property=id_property)
    if not spec:
        raise UnknownThematicSourceError("Thematic source spec must not be empty.")
    path_or_url = spec.removeprefix("geojson:") if spec.startswith("geojson:") else spec
    if _is_url(path_or_url):
        return GeoJsonUrlLoader(url=path_or_url, id_property=id_property)
    return GeoJsonFileLoader(path_to_file=path_or_url, id_property=id_property)


def resolve_reference_loader(
    spec: "str | Dict[str, Any]",
    aligner: Aligner,
    id_property: str = "id",
    **extra: Any,
) -> Loader:
    """
    Builds a reference `Loader` from a simple spec: a string (one of the
    prefixed forms below) or an inline GeoJSON `FeatureCollection` dict.

    Parameters
    ----------
    spec : str or dict
        One of the prefixed forms listed by `list_reference_sources` (e.g.
        ``geojson:<path_or_url>``, ``grb:<GRB_TYPE>``,
        ``grb-fiscal:<year>``, ``be-cadastral``, ``nl-brk:<BRK_TYPE>`` or
        ``osm:<preset>``) -- or an inline GeoJSON `FeatureCollection` dict,
        useful for callers (e.g. an MCP tool argument) that already hold the
        reference data in memory rather than as a file/URL.
    aligner : Aligner
        The aligner the loader will be attached to. Most reference loaders
        here need the aligner's thematic data already loaded to derive their
        spatial extent.
    id_property : str, default "id"
        The GeoJSON property used as the unique feature identifier. Ignored
        by loaders that define their own identifier (e.g. GRB).
    **extra : Any
        Extra keyword arguments forwarded to the underlying loader (e.g.
        ``partition=500`` for GRB/BRK/BE-cadastral, ``osm_tags={...}`` to
        override the ``osm:`` preset, ``service="wfs"`` for ``be-cadastral``).

    Raises
    ------
    UnknownReferenceSourceError
        If `spec` does not match any known prefix.
    """

    if isinstance(spec, dict):
        return GeoJsonLoader(data=spec, id_property=id_property, is_reference=True)

    if not spec:
        raise UnknownReferenceSourceError("Reference source spec must not be empty.")

    if spec.startswith("geojson:") or _is_url(spec):
        path_or_url = (
            spec.removeprefix("geojson:") if spec.startswith("geojson:") else spec
        )
        if _is_url(path_or_url):
            return GeoJsonUrlLoader(
                url=path_or_url, id_property=id_property, is_reference=True
            )
        return GeoJsonFileLoader(
            path_to_file=path_or_url, id_property=id_property, is_reference=True
        )

    if spec.startswith("grb-fiscal:"):
        # Imported lazily: see the `grb:` branch below for why.
        from brdr.be.grb.loader import GRBFiscalParcelLoader

        year = spec.removeprefix("grb-fiscal:").strip()
        return GRBFiscalParcelLoader(
            year=year,
            aligner=aligner,
            partition=extra.get("partition", DEFAULT_PARTITION),
        )

    if spec.startswith("grb:"):
        # Imported lazily: brdr.be.grb.enums performs a network call at import
        # time (with an offline fallback) to build the GRBType enum, and
        # osmnx/geopandas-heavy imports shouldn't be paid for by callers who
        # never use GRB.
        from brdr.be.grb.enums import GRBType
        from brdr.be.grb.loader import GRBActualLoader

        grb_type_name = spec.removeprefix("grb:").strip().upper()
        grb_type = _lookup_enum_member(GRBType, grb_type_name, label="GRB type")
        return GRBActualLoader(
            grb_type=grb_type,
            aligner=aligner,
            partition=extra.get("partition", DEFAULT_PARTITION),
        )

    if spec == "be-cadastral" or spec.startswith("be-cadastral:"):
        if spec.removeprefix("be-cadastral").removeprefix(":").strip():
            raise UnknownReferenceSourceError(
                f"Unknown reference source {spec!r}: `be-cadastral` takes no " "suffix."
            )
        from brdr.be.be import BeCadastralParcelLoader

        return BeCadastralParcelLoader(
            aligner=aligner,
            partition=extra.get("partition", DEFAULT_PARTITION),
            service=extra.get("service", "arcgis"),
        )

    if spec.startswith("nl-brk:"):
        from brdr.nl.enums import BRKType
        from brdr.nl.loader import BRKLoader

        brk_type_name = spec.removeprefix("nl-brk:").strip()
        brk_type = _lookup_enum_member(BRKType, brk_type_name, label="BRK type")
        return BRKLoader(
            brk_type=brk_type,
            aligner=aligner,
            partition=extra.get("partition", DEFAULT_PARTITION),
        )

    if spec.startswith("osm:"):
        from brdr.osm.loader import OSMLoader

        preset = spec.removeprefix("osm:").strip().lower()
        osm_tags = extra.get("osm_tags")
        if osm_tags is None:
            try:
                osm_tags = _OSM_PRESETS[preset]
            except KeyError as exc:
                valid = ", ".join(_OSM_PRESETS)
                raise UnknownReferenceSourceError(
                    f"Unknown OSM preset {preset!r}. Valid options: {valid}, or pass "
                    "reference_kwargs={'osm_tags': {...}} for custom tags."
                ) from exc
        return OSMLoader(osm_tags=osm_tags, aligner=aligner)

    valid_prefixes = ", ".join(src.prefix for src in REFERENCE_SOURCES)
    raise UnknownReferenceSourceError(
        f"Unknown reference source {spec!r}. Supported prefixes: {valid_prefixes}."
    )


@dataclasses.dataclass
class AlignmentRun:
    """
    Bundles an `Aligner` with its `AlignerResult`.

    The `AlignerResult` export methods need the originating `Aligner`
    instance for CRS/thematic-data context, so CLI and MCP code would
    otherwise have to thread both objects around separately.
    """

    aligner: Aligner
    result: AlignerResult

    def to_geojson(
        self,
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        add_metadata: bool = False,
        add_original_attributes: bool = False,
    ) -> Dict[str, Any]:
        """One GeoJSON FeatureCollection per result geometry (`result`,
        `result_diff`, ...), keyed by its name."""
        return {
            name: self.result.to_geojson(
                self.aligner,
                result_type=result_type,
                geometry=name,
                include_metadata=add_metadata,
                add_original_attributes=add_original_attributes,
            )
            for name in RESULT_GEOMETRY_NAMES
        }

    def save(
        self,
        path: str,
        result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS,
        add_metadata: bool = False,
        add_original_attributes: bool = False,
    ) -> None:
        """Writes one ``{result_type}_{geometry}.geojson`` file per result
        geometry into the directory `path`."""
        for name in RESULT_GEOMETRY_NAMES:
            self.result.to_geojson_file(
                self.aligner,
                os.path.join(path, f"{result_type.value}_{name}.geojson"),
                result_type=result_type,
                geometry=name,
                include_metadata=add_metadata,
                add_original_attributes=add_original_attributes,
            )

    def summarize(
        self, result_type: AlignerResultType = AlignerResultType.PROCESSRESULTS
    ) -> Dict[str, Any]:
        """Builds a small JSON-friendly summary to show alongside (not instead
        of) the full GeoJSON export: the number of thematic features, the
        relevant distances in the result, the number of results, and a count
        per `ProcessRemark` and (for evaluated predictions) per `Evaluation`."""

        enriched = self.result.get_results(
            aligner=self.aligner, result_type=result_type
        )
        distances: set = set()
        result_count = 0
        remarks: Dict[str, int] = {}
        evaluations: Dict[str, int] = {}
        for distance_results in enriched.values():
            for distance, process_result in distance_results.items():
                distances.add(distance)
                if not process_result:
                    continue
                result_count += 1
                properties = process_result.get("properties", {})
                # REMARK_FIELD_NAME holds a list of ProcessRemark values (or
                # plain strings for custom processors), accumulated per step.
                for remark in properties.get(REMARK_FIELD_NAME, []):
                    key = _label(remark)
                    remarks[key] = remarks.get(key, 0) + 1
                evaluation = properties.get(EVALUATION_FIELD_NAME)
                if evaluation is not None:
                    key = _label(evaluation)
                    evaluations[key] = evaluations.get(key, 0) + 1
        summary: Dict[str, Any] = {
            "thematic_feature_count": len(enriched),
            "relevant_distances": sorted(distances),
            "result_count": result_count,
            "remarks": remarks,
        }
        if evaluations:
            summary["evaluations"] = evaluations
        return summary


def _label(value: Any) -> str:
    return value.value if hasattr(value, "value") else str(value)


def _load_thematic_and_reference(
    thematic: Source,
    reference: Source,
    *,
    id_property: str,
    reference_id_property: str,
    crs: str,
    processor_id: ProcessorID,
    processor_config: Optional[ProcessorConfig],
    aligner_config: Optional[AlignerConfig],
    reference_kwargs: Optional[Dict[str, Any]],
) -> Aligner:
    """Shared setup for `run_alignment`/`run_prediction`/`run_evaluation`: builds
    an `Aligner` with the requested processor and loads both datasets into it."""

    processor = build_processor(processor_id, processor_config)
    aligner = Aligner(crs=crs, config=aligner_config, processor=processor)
    aligner.load_thematic_data(
        resolve_thematic_loader(thematic, id_property=id_property)
    )
    aligner.load_reference_data(
        resolve_reference_loader(
            reference,
            aligner,
            id_property=reference_id_property,
            **(reference_kwargs or {}),
        )
    )
    return aligner


def run_alignment(
    thematic: Source,
    reference: Source,
    relevant_distances: Iterable[float],
    *,
    id_property: str = "id",
    reference_id_property: str = "id",
    crs: str,
    thematic_ids: Optional[List[InputId]] = None,
    processor_id: ProcessorID = ProcessorID.ALIGNER,
    processor_config: Optional[ProcessorConfig] = None,
    aligner_config: Optional[AlignerConfig] = None,
    reference_kwargs: Optional[Dict[str, Any]] = None,
) -> AlignmentRun:
    """
    Loads thematic + reference data and runs `Aligner.process`, in one call.

    This is the operation backing ``brdr align`` and the MCP
    ``align_geometry`` tool.

    Parameters
    ----------
    thematic : str or dict
        Thematic-source spec or inline GeoJSON, see `resolve_thematic_loader`.
    reference : str or dict
        Reference-source spec or inline GeoJSON, see `resolve_reference_loader` and
        `list_reference_sources`.
    relevant_distances : Iterable[float]
        Distances (in meters) to align at. Must contain at least one value.
    id_property : str, default "id"
        Identifier property for the thematic GeoJSON.
    reference_id_property : str, default "id"
        Identifier property for a GeoJSON-based reference source. Ignored by
        loaders that define their own identifier (e.g. GRB).
    crs : str
        Required working CRS (e.g. "EPSG:3812" or "EPSG:31370"); both inputs
        are assumed to be in this CRS. No reprojection is done.
    thematic_ids : list, optional
        Specific thematic IDs to process. If None, every loaded thematic
        feature is processed.
    processor_id : ProcessorID, default ProcessorID.ALIGNER
        Which processor class to use (mirrors brdrQ's processor dropdown).
    processor_config : ProcessorConfig, optional
        Overrides the default geometric-processing configuration.
    aligner_config : AlignerConfig, optional
        Overrides correction_distance/diff_metric/mitre_limit/... defaults.
    reference_kwargs : dict, optional
        Extra keyword arguments forwarded to the reference loader (e.g.
        ``{"partition": 500}`` for GRB).

    Returns
    -------
    AlignmentRun
    """

    distances = list(relevant_distances)
    if not distances:
        raise ValueError("relevant_distances must contain at least one value.")

    aligner = _load_thematic_and_reference(
        thematic,
        reference,
        id_property=id_property,
        reference_id_property=reference_id_property,
        crs=crs,
        processor_id=processor_id,
        processor_config=processor_config,
        aligner_config=aligner_config,
        reference_kwargs=reference_kwargs,
    )

    result = aligner.process(relevant_distances=distances, thematic_ids=thematic_ids)
    return AlignmentRun(aligner=aligner, result=result)


def run_prediction(
    thematic: Source,
    reference: Source,
    relevant_distances: Optional[Iterable[float]] = None,
    *,
    id_property: str = "id",
    reference_id_property: str = "id",
    crs: str,
    thematic_ids: Optional[List[InputId]] = None,
    diff_metric: Optional[DiffMetric] = None,
    processor_id: ProcessorID = ProcessorID.ALIGNER,
    processor_config: Optional[ProcessorConfig] = None,
    aligner_config: Optional[AlignerConfig] = None,
    reference_kwargs: Optional[Dict[str, Any]] = None,
) -> AlignmentRun:
    """
    Loads thematic + reference data and runs `Aligner.predict`, in one call.

    This is the operation backing ``brdr predict`` and the MCP
    ``predict_alignment`` tool. See `Aligner.predict` for the
    stability/prediction-scoring semantics: export with
    `AlignerResultType.PREDICTIONS` for the stable candidates only, or
    `AlignerResultType.PROCESSRESULTS` for the results of every distance.
    `diff_metric` overrides `AlignerConfig.diff_metric` for this call.
    """

    aligner = _load_thematic_and_reference(
        thematic,
        reference,
        id_property=id_property,
        reference_id_property=reference_id_property,
        crs=crs,
        processor_id=processor_id,
        processor_config=processor_config,
        aligner_config=aligner_config,
        reference_kwargs=reference_kwargs,
    )

    distances: Optional[List[float]] = (
        list(relevant_distances) if relevant_distances is not None else None
    )
    result = aligner.predict(
        relevant_distances=distances,
        thematic_ids=thematic_ids,
        diff_metric=diff_metric,
    )
    return AlignmentRun(aligner=aligner, result=result)


def run_evaluation(
    thematic: Source,
    reference: Source,
    relevant_distances: Optional[Iterable[float]] = None,
    *,
    id_property: str = "id",
    reference_id_property: str = "id",
    crs: str,
    thematic_ids: Optional[List[InputId]] = None,
    full_reference_strategy: FullReferenceStrategy = (
        FullReferenceStrategy.NO_FULL_REFERENCE
    ),
    max_predictions: int = -1,
    multi_to_best_prediction: bool = True,
    processor_id: ProcessorID = ProcessorID.ALIGNER,
    processor_config: Optional[ProcessorConfig] = None,
    aligner_config: Optional[AlignerConfig] = None,
    reference_kwargs: Optional[Dict[str, Any]] = None,
) -> AlignmentRun:
    """
    Loads thematic + reference data and runs `Aligner.evaluate`, in one call.

    This is the operation backing ``brdr evaluate`` and the MCP
    ``evaluate_alignment`` tool. See `Aligner.evaluate` for the semantics of
    `relevant_distances`/`full_reference_strategy`/`max_predictions`/
    `multi_to_best_prediction` -- `prediction_strategy_to_params` offers a
    friendlier `PredictionStrategy` (ALL/BEST/ORIGINAL) alternative to the
    last two, matching brdrQ's own "Prediction strategy" dropdown.
    """

    aligner = _load_thematic_and_reference(
        thematic,
        reference,
        id_property=id_property,
        reference_id_property=reference_id_property,
        crs=crs,
        processor_id=processor_id,
        processor_config=processor_config,
        aligner_config=aligner_config,
        reference_kwargs=reference_kwargs,
    )

    distances: Optional[List[float]] = (
        list(relevant_distances) if relevant_distances is not None else None
    )
    result = aligner.evaluate(
        relevant_distances=distances,
        thematic_ids=thematic_ids,
        full_reference_strategy=full_reference_strategy,
        max_predictions=max_predictions,
        multi_to_best_prediction=multi_to_best_prediction,
    )
    return AlignmentRun(aligner=aligner, result=result)


def run_grb_actualisation(
    thematic: Source,
    *,
    id_property: str = "id",
    id_theme_fieldname: Optional[str] = None,
    base_metadata_field: str = METADATA_FIELD_NAME,
    grb_type_name: str = DEFAULT_GRB_TYPE,
    max_distance_for_actualisation: float = DEFAULT_MAX_DISTANCE_FOR_ACTUALISATION,
    prediction_strategy: PredictionStrategy = PredictionStrategy.ALL,
    full_reference_strategy: FullReferenceStrategy = (
        FullReferenceStrategy.NO_FULL_REFERENCE
    ),
    crs: str = GRB_DEFAULT_CRS,
    attributes: bool = True,
    max_workers: Optional[int] = None,
    processor_id: ProcessorID = ProcessorID.ALIGNER,
    processor_config: Optional[ProcessorConfig] = None,
) -> Dict[str, Any]:
    """
    Re-evaluates a thematic GeoJSON (file/URL or inline) against the latest
    Flemish GRB.

    This is the operation backing ``brdr actualize-grb`` and wraps
    `brdr.be.grb.grb.update_featurecollection_to_actual_grb` -- the function
    behind brdrQ's "auto-update borders" algorithm. Unlike
    `run_alignment`/`run_prediction`/`run_evaluation`, the underlying brdr
    function builds its own `Aligner` internally and returns plain GeoJSON,
    not an `AlignmentRun`.

    Parameters
    ----------
    thematic : str or dict
        Thematic-source spec or inline GeoJSON, see `resolve_thematic_loader`.
    id_property : str, default "id"
        Identifier property for the thematic GeoJSON; also used as
        `id_theme_fieldname` unless that is given explicitly.
    id_theme_fieldname : str, optional
        Property field name holding each feature's unique id. Defaults to
        `id_property`.
    base_metadata_field : str, default brdr.constants.METADATA_FIELD_NAME
        Attribute field storing the existing alignment observation (JSON),
        used to determine the last version date.
    grb_type_name : str, default "ADP"
        GRB collection to align against (by `GRBType` member name).
    max_distance_for_actualisation : float, default 2.0
        Maximum distance (in meters) to search for a new alignment; checked
        in 0.1m steps.
    prediction_strategy : PredictionStrategy, default PredictionStrategy.ALL
        Maps to `max_predictions`/`multi_to_best_prediction` via
        `prediction_strategy_to_params`.
    full_reference_strategy : FullReferenceStrategy, default NO_FULL_REFERENCE
        Prefers predictions backed by full-reference geometries when set.
    crs : str, default GRB_DEFAULT_CRS (EPSG:3812, Belgian Lambert 2008)
        CRS of the thematic data. No reprojection is done.
    attributes : bool, default True
        Whether to include the original thematic attributes in the result.
    max_workers : int, optional
        Number of parallel threads to use for processing.
    processor_id : ProcessorID, default ProcessorID.ALIGNER
        Processor used for the alignment, see `build_processor`.
    processor_config : ProcessorConfig, optional
        Configuration of that processor (e.g. `od_strategy`, `snap_strategy`,
        `threshold_overlap_percentage`). Default: `ProcessorConfig()`.

    Returns
    -------
    dict
        One GeoJSON FeatureCollection per result geometry (`result`,
        `result_diff`, ...), keyed by its name, with the evaluated
        predictions and their metadata.
    """

    # Imported lazily: see the `grb:` branch in resolve_reference_loader.
    from brdr.be.grb.enums import GRBType
    from brdr.be.grb.grb import update_featurecollection_to_actual_grb

    grb_type = _lookup_enum_member(
        GRBType, grb_type_name.strip().upper(), label="GRB type"
    )

    loader = resolve_thematic_loader(thematic, id_property=id_property)
    featurecollection = getattr(loader, "input", None)
    if not featurecollection:
        raise UnknownThematicSourceError(
            f"Thematic source {thematic!r} did not resolve to a GeoJSON "
            "FeatureCollection (actualize-grb needs a GeoJSON thematic source)."
        )

    max_predictions, multi_to_best_prediction = prediction_strategy_to_params(
        prediction_strategy
    )
    return update_featurecollection_to_actual_grb(
        featurecollection,
        id_theme_fieldname=id_theme_fieldname or id_property,
        base_metadata_field=base_metadata_field,
        grb_type=grb_type,
        max_distance_for_actualisation=max_distance_for_actualisation,
        max_predictions=max_predictions,
        full_reference_strategy=full_reference_strategy,
        multi_to_best_prediction=multi_to_best_prediction,
        crs=crs,
        attributes=attributes,
        max_workers=max_workers,
        processor=build_processor(processor_id, processor_config),
    )


def summarize_grb_actualisation(featurecollections: Dict[str, Any]) -> Dict[str, Any]:
    """Builds a small JSON-friendly summary of a `run_grb_actualisation`
    result: see `brdr.be.grb.grb.summarize_grb_actualisation` (row count and
    count per `Evaluation` label, plus counts per input feature: total, not
    affected by a GRB change, affected but unchanged, evaluated)."""
    # Imported lazily: see the `grb:` branch in resolve_reference_loader.
    from brdr.be.grb.grb import summarize_grb_actualisation as _summarize

    return _summarize(featurecollections)
