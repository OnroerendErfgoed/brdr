"""
The processor registry: one list of processors, everything else derived.

This module is a *leaf* (standard library only), so `brdr.enums` can build
`ProcessorID` from it without an import cycle with `brdr.processor` (whose
modules import `brdr.enums`). Processor classes are therefore referenced
lazily, as ``"module:ClassName"``, and imported on first use.
The public entry points are re-exported from `brdr.processor.registry`
and `brdr.processor`.

Derived from the list below:

- `brdr.enums.ProcessorID` (built-in members only; the values are persisted in
  result metadata and stay frozen),
- `brdr.ops.ProcessorChoice` (CLI / MCP names),
- `brdr.ops.build_processor` and `brdr.ops.resolve_processor_id`,
- which `ProcessorConfig` fields each processor reads (`ProcessorSpec.config_fields`,
  `SHARED_CONFIG_FIELDS`, `config_field_owners`), used to group `brdr config init`
  and the docs. `tests/test_processor_config_fields.py` checks the lists against
  the source, so a new `config.<field>` read cannot be forgotten.
"""

import dataclasses
import importlib
from typing import Any
from typing import List
from typing import Optional
from typing import Tuple
from typing import Type
from typing import Union

#: `ProcessorConfig` fields read by the shared machinery of `BaseProcessor`
#: (open domain, circle filter, search buffer, area limit): they apply to every
#: processor, and are not repeated in `ProcessorSpec.config_fields`.
SHARED_CONFIG_FIELDS: Tuple[str, ...] = (
    "area_limit",
    "od_strategy",
    "threshold_circle_ratio",
    "buffer_multiplication_factor",
)

_DIEUSSAERT_FIELDS: Tuple[str, ...] = (
    "multi_as_single_modus",
    "max_outer_buffer",
    "threshold_overlap_percentage",
    "threshold_exclusion_area",
    "threshold_exclusion_percentage",
    "threshold_inclusion_percentage",
    "angle_threshold_degrees",
    "partial_snapping",
    "partial_snap_strategy",
    "partial_snap_max_segment_length",
)
_SNAP_FIELDS: Tuple[str, ...] = (
    "max_outer_buffer",
    "snap_strategy",
    "snap_max_segment_length",
    "angle_threshold_degrees",
)
_NETWORK_DIRECTED_FIELDS: Tuple[str, ...] = (
    "snap_strategy",
    "angle_threshold_degrees",
    "network_graph_backend",
    "network_oneway_field",
    "network_oneway_forward_values",
    "network_oneway_reverse_values",
    "network_allow_connector_edges_when_directed",
    "network_directed_connector_penalty_factor",
    "network_max_paths",
    "network_corridor_factor",
    "network_path_scoring",
)
_NETWORK_FIELDS: Tuple[str, ...] = ("network_use_directed_graph",) + (
    _NETWORK_DIRECTED_FIELDS
)
_ANCHOR_DIRECTED_FIELDS: Tuple[str, ...] = (
    "max_outer_buffer",
    "snap_strategy",
    "angle_threshold_degrees",
    "max_anchor_distance",
    "network_graph_backend",
    "network_oneway_field",
    "network_oneway_forward_values",
    "network_oneway_reverse_values",
    "network_max_paths",
    "network_corridor_factor",
    "network_path_scoring",
)


def _union(*groups: Tuple[str, ...]) -> Tuple[str, ...]:
    out: List[str] = []
    for group in groups:
        out.extend(f for f in group if f not in out)
    return tuple(out)


@dataclasses.dataclass(frozen=True)
class ProcessorSpec:
    """
    One registered processor.

    Attributes
    ----------
    name : str
        Name of the `ProcessorID` member, e.g. ``"SNAP"``.
    id : str
        Stable processor id stored in result metadata, e.g.
        ``"2024:snap2024a"``. Never change it for an existing processor.
    cls : type or str
        The processor class, or ``"module:ClassName"`` to import it lazily.
    cli_name : str
        User-facing name for ``--processor`` (CLI) and the MCP tools, e.g.
        ``"directed-network"``.
    config_fields : tuple of str, optional
        The `ProcessorConfig` fields this processor reads, apart from
        `SHARED_CONFIG_FIELDS`, including those read by the processors it
        inherits from or delegates to. Fields it does not list are ignored by
        it (no warning). Empty for a custom processor that does not declare it.
    """

    name: str
    id: str
    cls: Union[type, str]
    cli_name: str
    config_fields: Tuple[str, ...] = ()

    @property
    def all_config_fields(self) -> Tuple[str, ...]:
        """`SHARED_CONFIG_FIELDS` plus `config_fields`."""
        return _union(SHARED_CONFIG_FIELDS, self.config_fields)

    def resolve(self) -> type:
        """Returns the processor class, importing it when needed."""
        if isinstance(self.cls, str):
            module, _, attr = self.cls.partition(":")
            return getattr(importlib.import_module(module), attr)
        return self.cls

    @property
    def choice_name(self) -> str:
        """Member name of the `ProcessorChoice` enum (``cli_name`` as identifier)."""
        return self.cli_name.replace("-", "_")


# Order = order of `ProcessorChoice` (CLI / MCP listings): the default first.
_BUILTIN: Tuple[ProcessorSpec, ...] = (
    ProcessorSpec(
        "ALIGNER",
        "2024:aligner2024a",
        "brdr.processor.aligner_geometry:AlignerGeometryProcessor",
        "aligner",
        _union(_DIEUSSAERT_FIELDS, _NETWORK_FIELDS),
    ),
    ProcessorSpec(
        "DIEUSSAERT",
        "2024:dieussaert2024a",
        "brdr.processor.dieussaert:DieussaertGeometryProcessor",
        "dieussaert",
        _DIEUSSAERT_FIELDS,
    ),
    ProcessorSpec(
        "SNAP",
        "2024:snap2024a",
        "brdr.processor.snap:SnapGeometryProcessor",
        "snap",
        _SNAP_FIELDS,
    ),
    ProcessorSpec(
        "NETWORK",
        "2024:network2024a",
        "brdr.processor.network:NetworkGeometryProcessor",
        "network",
        _NETWORK_FIELDS,
    ),
    ProcessorSpec(
        "ANCHOR",
        "2024:anchor2024a",
        "brdr.processor.anchor:AnchorGeometryProcessor",
        "anchor",
        _union(_ANCHOR_DIRECTED_FIELDS, ("network_use_directed_graph",)),
    ),
    ProcessorSpec(
        "TOPOLOGY",
        "2024:topology2024a",
        "brdr.processor.topology:TopologyProcessor",
        "topology",
        _NETWORK_FIELDS,
    ),
    ProcessorSpec(
        "DIRECTED_NETWORK",
        "2026:directed_network2026a",
        "brdr.processor.network:DirectedNetworkGeometryProcessor",
        "directed-network",
        _NETWORK_DIRECTED_FIELDS,
    ),
    ProcessorSpec(
        "DIRECTED_ANCHOR",
        "2026:directed_anchor2026a",
        "brdr.processor.anchor:DirectedAnchorGeometryProcessor",
        "directed-anchor",
        _ANCHOR_DIRECTED_FIELDS,
    ),
)

# `ProcessorID` lists its members in a historical order that differs from the
# order above; kept so iteration order of the enum does not change.
_PROCESSOR_ID_ORDER: Tuple[str, ...] = (
    "DIEUSSAERT",
    "SNAP",
    "NETWORK",
    "ANCHOR",
    "ALIGNER",
    "TOPOLOGY",
    "DIRECTED_NETWORK",
    "DIRECTED_ANCHOR",
)

_SPECS: List[ProcessorSpec] = list(_BUILTIN)
# Enums that must learn about processors registered later (see `_attach_enum`).
_choice_enum: Optional[Any] = None


def builtin_specs() -> Tuple[ProcessorSpec, ...]:
    """The built-in processors, in `ProcessorChoice` order."""
    return _BUILTIN


def config_field_owners() -> dict:
    """
    ``{ProcessorConfig field: (cli names of the processors that read it)}`` for
    the registered processors, in registry order. Fields that no registered
    processor reads are not in the result.
    """
    owners: dict = {}
    for spec in _SPECS:
        for field in spec.all_config_fields:
            owners.setdefault(field, []).append(spec.cli_name)
    return {field: tuple(names) for field, names in owners.items()}


def processor_id_members() -> List[Tuple[str, str]]:
    """``(member name, value)`` pairs for building `ProcessorID`."""
    by_name = {s.name: s for s in _BUILTIN}
    return [(name, by_name[name].id) for name in _PROCESSOR_ID_ORDER]


def processor_choice_members() -> List[Tuple[str, str]]:
    """``(member name, value)`` pairs for building `ProcessorChoice`."""
    return [(s.choice_name, s.cli_name) for s in _SPECS]


def registered_specs() -> Tuple[ProcessorSpec, ...]:
    """All registered processors: built-in ones first, then custom ones."""
    return tuple(_SPECS)


def get_spec(processor_id: Any) -> ProcessorSpec:
    """
    Looks up a spec by processor id (a `ProcessorID` member or its string value).

    Raises
    ------
    ValueError
        If no processor with that id is registered.
    """
    key = getattr(processor_id, "value", processor_id)
    for spec in _SPECS:
        if spec.id == key:
            return spec
    valid = ", ".join(s.name for s in _SPECS)
    raise ValueError(f"Unknown processor id {processor_id!r}. Valid options: {valid}.")


def get_spec_by_cli_name(cli_name: str) -> ProcessorSpec:
    """Looks up a spec by its CLI / MCP name (`ProcessorChoice` value)."""
    for spec in _SPECS:
        if spec.cli_name == cli_name:
            return spec
    valid = ", ".join(s.cli_name for s in _SPECS)
    raise ValueError(f"Unknown processor {cli_name!r}. Valid options: {valid}.")


def get_processor_class(processor_id: Any) -> Type:
    """Returns the processor class registered for ``processor_id``."""
    return get_spec(processor_id).resolve()


def register_processor(
    cls: type,
    *,
    cli_name: str,
    processor_id: Optional[str] = None,
    name: Optional[str] = None,
    config_fields: Tuple[str, ...] = (),
) -> ProcessorSpec:
    """
    Makes a custom processor available to `build_processor`, the CLI
    ``--processor`` option and the MCP tools.

    Parameters
    ----------
    cls : type
        A `BaseProcessor` subclass with the usual
        ``(config, feedback=None)`` constructor.
    cli_name : str
        User-facing name, e.g. ``"my-snap"`` (lowercase letters, digits, ``-``
        and ``_``).
    processor_id : str, optional
        Stable id stored in result metadata. Defaults to ``cls.processor_id``.
    name : str, optional
        Name used in messages. Defaults to the upper-cased ``cli_name``.
    config_fields : tuple of str, optional
        The `ProcessorConfig` fields the processor reads, apart from
        `SHARED_CONFIG_FIELDS` (see `ProcessorSpec.config_fields`).

    Returns
    -------
    ProcessorSpec

    Raises
    ------
    ValueError
        If the id or the name is empty, malformed or already registered.

    Notes
    -----
    `ProcessorID` stays the fixed set of built-in ids (a processor's id is
    persisted in result metadata, so it is a plain string for custom
    processors); `build_processor` and `resolve_processor_id` accept both.
    Register before the CLI app is imported, or the new name is not in its
    ``--processor`` choices yet.
    """
    processor_id = processor_id or getattr(cls, "processor_id", None)
    processor_id = getattr(processor_id, "value", processor_id)
    if not isinstance(processor_id, str) or not processor_id:
        raise ValueError(
            "A processor needs a non-empty id: pass processor_id= or set "
            "`processor_id` on the class."
        )
    if (
        not isinstance(cli_name, str)
        or not cli_name
        or not cli_name.replace("-", "").replace("_", "").isalnum()
        or cli_name != cli_name.lower()
    ):
        raise ValueError(
            f"Invalid processor name {cli_name!r}: use lowercase letters, "
            "digits, '-' and '_'."
        )
    for spec in _SPECS:
        if spec.id == processor_id:
            raise ValueError(f"Processor id {processor_id!r} is already registered")
        if spec.cli_name == cli_name or spec.choice_name == cli_name.replace("-", "_"):
            raise ValueError(f"Processor name {cli_name!r} is already registered")
    spec = ProcessorSpec(
        name or cli_name.upper().replace("-", "_"),
        processor_id,
        cls,
        cli_name,
        tuple(config_fields),
    )
    if spec.name in {s.name for s in _SPECS}:
        raise ValueError(f"Processor name {spec.name!r} is already registered")
    _SPECS.append(spec)
    if _choice_enum is not None:
        _extend_enum(_choice_enum, spec.choice_name, spec.cli_name)
    return spec


def unregister_processor(processor_id: Any) -> None:
    """
    Removes a processor registered with `register_processor` (mainly for
    tests). Built-in processors cannot be removed.
    """
    spec = get_spec(processor_id)
    if spec in _BUILTIN:
        raise ValueError(f"Built-in processor {spec.name} cannot be unregistered")
    _SPECS.remove(spec)
    if _choice_enum is not None:
        _shrink_enum(_choice_enum, spec.choice_name, spec.cli_name)


def _attach_enum(enum_cls: Any) -> None:
    """Called by `brdr.ops` so later registrations extend `ProcessorChoice`."""
    global _choice_enum
    _choice_enum = enum_cls
    for spec in _SPECS:
        if spec.choice_name not in enum_cls.__members__:
            _extend_enum(enum_cls, spec.choice_name, spec.cli_name)


def _extend_enum(enum_cls: Any, member_name: str, value: str) -> None:
    """Adds a member to an existing ``str`` Enum (Enum has no public way)."""
    if member_name in enum_cls.__members__:
        return
    member = str.__new__(enum_cls, value)
    member._name_ = member_name
    member._value_ = value
    member.__objclass__ = enum_cls
    member._sort_order_ = len(enum_cls._member_names_)
    type.__setattr__(enum_cls, member_name, member)
    enum_cls._member_names_.append(member_name)
    enum_cls._member_map_[member_name] = member
    enum_cls._value2member_map_[value] = member


def _shrink_enum(enum_cls: Any, member_name: str, value: str) -> None:
    if member_name not in enum_cls.__members__:
        return
    type.__delattr__(enum_cls, member_name)
    enum_cls._member_names_.remove(member_name)
    del enum_cls._member_map_[member_name]
    enum_cls._value2member_map_.pop(value, None)


__all__: List[str] = [
    "ProcessorSpec",
    "SHARED_CONFIG_FIELDS",
    "config_field_owners",
    "register_processor",
    "unregister_processor",
    "registered_specs",
    "get_spec",
    "get_spec_by_cli_name",
    "get_processor_class",
]
