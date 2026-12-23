"""
Which `ProcessorConfig` fields does each processor read? (#505, part 4a)

The registry (`ProcessorSpec.config_fields`) is the single list behind the
grouping in `brdr config init` and the "which parameter applies to which
processor" table in the docs. These tests read the processor modules with
`ast`, so a new ``self.config.<field>`` read that is not declared fails here.
"""

import ast
import dataclasses
from pathlib import Path

import pytest

import brdr.processor
from brdr.config_schema import describe_processor_config
from brdr.configs import ProcessorConfig
from brdr.processor_registry import SHARED_CONFIG_FIELDS
from brdr.processor_registry import builtin_specs
from brdr.processor_registry import config_field_owners

PROCESSOR_DIR = Path(brdr.processor.__file__).parent
CONFIG_FIELDS = {f.name for f in dataclasses.fields(ProcessorConfig)}


def _config_reads(path: Path) -> set:
    """Names read as ``config.<x>`` or ``<anything>.config.<x>`` in a module."""
    reads = set()
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if not isinstance(node, ast.Attribute):
            continue
        base = node.value
        is_config = (isinstance(base, ast.Name) and base.id == "config") or (
            isinstance(base, ast.Attribute) and base.attr == "config"
        )
        if is_config:
            reads.add(node.attr)
    return reads


def _module_reads() -> dict:
    """Reads per processor module; a package (`base/`, `dieussaert/`, #506)
    counts as one module, named after the package."""
    reads: dict = {}
    for p in sorted(PROCESSOR_DIR.rglob("*.py")):
        name = p.relative_to(PROCESSOR_DIR).parts[0].removesuffix(".py")
        if name in ("__init__", "registry"):
            continue
        reads.setdefault(name, set()).update(_config_reads(p))
    return reads


def _declared_for_module(module_stem: str) -> set:
    """Fields declared by the processors whose class lives in the module."""
    declared = set()
    for spec in builtin_specs():
        if spec.cls.partition(":")[0].rpartition(".")[2] == module_stem:
            declared |= set(spec.all_config_fields)
    return declared


def test_every_config_read_is_declared_for_its_processor():
    all_declared = set()
    for spec in builtin_specs():
        all_declared |= set(spec.all_config_fields)
    problems = []
    for module, reads in _module_reads().items():
        # base.py holds the shared machinery and the directed-graph helpers
        # used by several processors: any declared field may be read there.
        allowed = all_declared if module == "base" else _declared_for_module(module)
        allowed = allowed | set(SHARED_CONFIG_FIELDS)
        missing = sorted(reads - allowed)
        if missing:
            problems.append(f"brdr/processor/{module}.py reads {missing}")
    assert not problems, (
        "Declare these ProcessorConfig fields in `config_fields` of the processor "
        "spec in brdr/processor_registry.py: " + "; ".join(problems)
    )


def test_reads_are_real_config_fields():
    for module, reads in _module_reads().items():
        # `config.<x>` may also be another object called config; those names
        # would be flagged by the test above, unless they are real fields.
        unknown = reads - CONFIG_FIELDS
        assert not unknown or module == "base", (module, unknown)


def test_declared_names_are_real_config_fields():
    for spec in builtin_specs():
        unknown = set(spec.config_fields) - CONFIG_FIELDS
        assert not unknown, f"{spec.cli_name} declares unknown fields {unknown}"
        assert len(set(spec.config_fields)) == len(spec.config_fields)
    assert set(SHARED_CONFIG_FIELDS) <= CONFIG_FIELDS


def test_every_declared_field_is_read_somewhere():
    """A stale declaration (field no processor reads any more) fails."""
    reads = set().union(*_module_reads().values())
    declared = set().union(*(set(s.all_config_fields) for s in builtin_specs()))
    assert declared <= reads, sorted(declared - reads)


def test_every_config_field_has_an_owner():
    """A new ProcessorConfig field must be claimed by at least one processor."""
    unowned = CONFIG_FIELDS - set(config_field_owners())
    assert not unowned, f"No processor declares {sorted(unowned)}"


@pytest.mark.parametrize("spec", builtin_specs(), ids=lambda s: s.cli_name)
def test_directed_variants_force_the_directed_flag(spec):
    """The directed processors set `network_use_directed_graph` themselves."""
    if spec.cli_name.startswith("directed-"):
        assert "network_use_directed_graph" not in spec.config_fields


def test_describe_processor_config_still_covers_all_fields():
    assert {i.name for i in describe_processor_config()} == CONFIG_FIELDS


def test_docs_table_matches_registry():
    """The table in docs/parameter-cookbook.qmd is generated from the registry."""
    doc = (Path(__file__).parent.parent / "docs" / "parameter-cookbook.qmd").read_text(
        encoding="utf-8"
    )
    start = doc.index("<!-- config-field-table:start -->")
    end = doc.index("<!-- config-field-table:end -->")
    rows = [r for r in doc[start:end].splitlines() if r.startswith("| `")]
    specs = builtin_specs()
    expected = {
        f.name: {s.cli_name for s in specs if f.name in s.all_config_fields}
        for f in dataclasses.fields(ProcessorConfig)
    }
    actual = {}
    for row in rows[1:] if rows and "Field" in rows[0] else rows:
        cells = [c.strip() for c in row.strip("|").split("|")]
        actual[cells[0].strip("`")] = {
            s.cli_name for s, c in zip(specs, cells[1:]) if c == "x"
        }
    assert actual == expected
