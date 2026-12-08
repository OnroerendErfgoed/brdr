"""
(De)serialization helpers for `brdr.configs.ProcessorConfig`/`AlignerConfig`.

Plain-dict conversion (`*_from_dict`/`*_to_dict`) has no dependency beyond the
standard library, so it's safe to use from core `brdr` code. YAML support
(`load_config_yaml`, `generate_example_config_yaml`) is only needed by
user-facing tools (CLI, MCP) and imports PyYAML lazily, inside the functions
that need it, so plain `pip install brdr` keeps working without it.
"""

from __future__ import annotations

import dataclasses
import re
import textwrap
import typing
from enum import Enum
from typing import Any
from typing import Dict
from typing import Optional
from typing import Tuple
from typing import Type
from typing import TypeVar

from brdr.configs import AlignerConfig
from brdr.configs import ProcessorConfig

T = TypeVar("T")

#: Top-level sections of a brdr config YAML file.
CONFIG_SECTIONS = ("processor", "aligner")

_FIELD_LINE_RE = re.compile(r"^(?P<name>[A-Za-z_][A-Za-z0-9_]*)\s*:\s*(?P<type>.+)$")


@dataclasses.dataclass(frozen=True)
class FieldInfo:
    """One documented field of a config dataclass, used to build `brdr config init`."""

    name: str
    type: str
    default: Any
    description: str


def _parse_parameters_section(docstring: Optional[str]) -> Dict[str, Dict[str, str]]:
    """
    Parses the numpydoc-style "Parameters" section of a class docstring into
    ``{field_name: {"type": ..., "description": ...}}``.

    This is best-effort: if the docstring doesn't follow the expected layout,
    an empty dict is returned rather than raising, since it is only used to
    enrich generated comments (`brdr config init`), never to validate config.
    """

    if not docstring:
        return {}
    try:
        lines = textwrap.dedent(docstring).splitlines()
        start = None
        for i, line in enumerate(lines):
            if line.strip() == "Parameters":
                start = i + 2  # skip the "----------" underline
                break
        if start is None:
            return {}

        fields: Dict[str, Dict[str, str]] = {}
        name: Optional[str] = None
        type_: str = ""
        description: list = []

        def _flush() -> None:
            if name is not None:
                fields[name] = {
                    "type": type_.strip(),
                    "description": " ".join(d for d in description if d).strip(),
                }

        for line in lines[start:]:
            if not line.strip():
                continue
            indent = len(line) - len(line.lstrip(" "))
            stripped = line.strip()
            if indent == 0:
                match = _FIELD_LINE_RE.match(stripped)
                if match:
                    _flush()
                    name = match.group("name")
                    type_ = match.group("type")
                    description = []
                else:
                    # Any other indent-0 line (e.g. the next section header)
                    # ends the Parameters section.
                    break
            elif name is not None:
                description.append(stripped)
        _flush()
        return fields
    except Exception:
        return {}


def describe_dataclass_fields(cls: Type[Any]) -> Tuple[FieldInfo, ...]:
    """Returns `FieldInfo` for every field of a dataclass, combining
    `dataclasses.fields` (name/default) with its docstring (type/description)."""

    param_docs = _parse_parameters_section(cls.__doc__)
    infos = []
    for f in dataclasses.fields(cls):
        default = None if f.default is dataclasses.MISSING else f.default
        doc = param_docs.get(f.name, {})
        infos.append(
            FieldInfo(
                name=f.name,
                # numpydoc puts the default on the type line ("int, default
                # 3"); the default is reported separately.
                type=re.split(r",\s*default\b", doc.get("type") or str(f.type))[0],
                default=default,
                description=doc.get("description", ""),
            )
        )
    return tuple(infos)


def describe_processor_config() -> Tuple[FieldInfo, ...]:
    """Documented fields of `ProcessorConfig` (processor/snap/network settings)."""

    return describe_dataclass_fields(ProcessorConfig)


def describe_aligner_config() -> Tuple[FieldInfo, ...]:
    """Documented fields of `AlignerConfig` (correction_distance/diff_metric/...)."""

    return describe_dataclass_fields(AlignerConfig)


def _coerce_value(value: Any, type_hint: Any) -> Any:
    if value is None:
        return None
    origin = typing.get_origin(type_hint)
    if origin is typing.Union:
        args = [a for a in typing.get_args(type_hint) if a is not type(None)]
        return _coerce_value(value, args[0]) if args else value
    if isinstance(type_hint, type) and issubclass(type_hint, Enum):
        if isinstance(value, type_hint):
            return value
        try:
            return type_hint[value]  # by member name, e.g. "PREFER_VERTICES"
        except (KeyError, TypeError):
            return type_hint(value)  # by member value
    if origin is tuple and isinstance(value, (list, tuple)):
        return tuple(value)
    return value


def dataclass_from_dict(cls: Type[T], data: Dict[str, Any]) -> T:
    """Builds a `cls` instance from a plain dict, converting enum members (by
    name or value) and list->tuple fields along the way. Missing keys fall
    back to the dataclass defaults; unknown keys (e.g. a typo) raise a
    `ValueError` listing the valid field names."""

    hints = typing.get_type_hints(cls)
    valid = [f.name for f in dataclasses.fields(cls)]
    unknown = sorted(set(data) - set(valid))
    if unknown:
        raise ValueError(
            f"Unknown {cls.__name__} field(s): {', '.join(unknown)}. "
            f"Valid fields: {', '.join(valid)}."
        )
    kwargs = {}
    for f in dataclasses.fields(cls):
        if f.name not in data:
            continue
        kwargs[f.name] = _coerce_value(data[f.name], hints.get(f.name))
    return cls(**kwargs)


def dataclass_to_dict(instance: Any) -> Dict[str, Any]:
    """Inverse of `dataclass_from_dict`: enums become their member name, tuples
    become lists, so the result is directly YAML/JSON serializable."""

    data = {}
    for f in dataclasses.fields(instance):
        value = getattr(instance, f.name)
        if isinstance(value, Enum):
            data[f.name] = value.name
        elif isinstance(value, tuple):
            data[f.name] = list(value)
        else:
            data[f.name] = value
    return data


def processor_config_from_dict(data: Dict[str, Any]) -> ProcessorConfig:
    return dataclass_from_dict(ProcessorConfig, data)


def processor_config_to_dict(config: ProcessorConfig) -> Dict[str, Any]:
    return dataclass_to_dict(config)


def aligner_config_from_dict(data: Dict[str, Any]) -> AlignerConfig:
    return dataclass_from_dict(AlignerConfig, data)


def aligner_config_to_dict(config: AlignerConfig) -> Dict[str, Any]:
    return dataclass_to_dict(config)


def load_config_yaml(path: str) -> Dict[str, Any]:
    """Loads a brdr config YAML file into a plain dict with optional
    ``processor``/``aligner`` top-level sections. Requires PyYAML (`cli` extra)."""

    try:
        import yaml
    except ImportError as exc:  # pragma: no cover - exercised via cli extra
        raise ImportError(
            "Reading YAML config files requires PyYAML. Install it with "
            "`pip install brdr[cli]`."
        ) from exc

    with open(path, "r", encoding="utf-8") as f:
        try:
            data = yaml.safe_load(f) or {}
        except yaml.YAMLError as exc:
            raise ValueError(f"Invalid YAML in config file {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError(
            f"Config file {path} must contain a mapping with `processor` and/or "
            "`aligner` sections."
        )
    unknown = sorted(set(data) - set(CONFIG_SECTIONS))
    if unknown:
        raise ValueError(
            f"Unknown section(s) in config file {path}: {', '.join(unknown)}. "
            f"Valid sections: {', '.join(CONFIG_SECTIONS)}."
        )
    return data


def processor_config_from_yaml_file(path: str) -> Optional[ProcessorConfig]:
    section = load_config_yaml(path).get("processor")
    return processor_config_from_dict(section) if section else None


def aligner_config_from_yaml_file(path: str) -> Optional[AlignerConfig]:
    section = load_config_yaml(path).get("aligner")
    return aligner_config_from_dict(section) if section else None


def _yaml_scalar(value: Any) -> str:
    import yaml

    if isinstance(value, Enum):
        value = value.name
    elif isinstance(value, tuple):
        value = list(value)
    dumped = yaml.safe_dump(value, default_flow_style=True)
    # yaml.safe_dump appends a "...\n" document-end marker for bare
    # scalar/None documents (but not for collections); keep only the value.
    return dumped.splitlines()[0] if dumped else "null"


def generate_example_config_yaml() -> str:
    """
    Builds a fully-commented example YAML covering every `ProcessorConfig` and
    `AlignerConfig` field with its default value and description, used by
    ``brdr config init``. Requires PyYAML (`cli` extra).
    """

    lines = [
        "# brdr configuration file",
        "# Generated by `brdr config init` -- edit freely, remove what you don't need.",
        "",
    ]
    for section_name, cls in (
        ("processor", ProcessorConfig),
        ("aligner", AlignerConfig),
    ):
        lines.append(f"{section_name}:")
        for info in describe_dataclass_fields(cls):
            if info.description:
                for wrapped in textwrap.wrap(info.description, width=76):
                    lines.append(f"  # {wrapped}")
            lines.append(f"  # type: {info.type}")
            lines.append(f"  {info.name}: {_yaml_scalar(info.default)}")
            lines.append("")
    return "\n".join(lines).rstrip() + "\n"
