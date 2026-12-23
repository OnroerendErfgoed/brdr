"""Processor registry (#501): one list drives ProcessorID, ProcessorChoice and
build_processor; every processor is registered and documented."""

import importlib
import inspect
import pkgutil
import subprocess
import sys
from pathlib import Path

import pytest

import brdr.processor
from brdr import processor_registry as registry
from brdr.configs import ProcessorConfig
from brdr.enums import ProcessorID
from brdr.ops import ProcessorChoice
from brdr.ops import build_processor
from brdr.ops import resolve_processor_id
from brdr.processor import BaseProcessor
from brdr.processor.registry import register_processor
from brdr.processor.registry import unregister_processor

ROOT = Path(__file__).resolve().parent.parent


def _concrete_processor_classes():
    found = set()
    for info in pkgutil.iter_modules(brdr.processor.__path__):
        module = importlib.import_module(f"brdr.processor.{info.name}")
        for _, cls in inspect.getmembers(module, inspect.isclass):
            if (
                issubclass(cls, BaseProcessor)
                and cls is not BaseProcessor
                and not inspect.isabstract(cls)
                and cls.__module__.startswith("brdr.processor.")
            ):
                found.add(cls)
    return found


def _read(*parts):
    return (ROOT.joinpath(*parts)).read_text(encoding="utf-8")


# --- completeness: a forgotten registration fails here, not at runtime -----


def test_every_concrete_processor_class_is_registered():
    registered = {spec.resolve() for spec in registry.builtin_specs()}
    assert _concrete_processor_classes() == registered


def test_each_spec_matches_its_class_id():
    for spec in registry.builtin_specs():
        assert spec.resolve().processor_id == spec.id, spec.name


def test_enums_are_derived_from_the_registry():
    # Real Enum members; names, values and order are part of the public API
    # (persisted metadata, CLI/MCP schemas).
    assert [(m.name, m.value) for m in ProcessorID] == [
        ("DIEUSSAERT", "2024:dieussaert2024a"),
        ("SNAP", "2024:snap2024a"),
        ("NETWORK", "2024:network2024a"),
        ("ANCHOR", "2024:anchor2024a"),
        ("ALIGNER", "2024:aligner2024a"),
        ("TOPOLOGY", "2024:topology2024a"),
        ("DIRECTED_NETWORK", "2026:directed_network2026a"),
        ("DIRECTED_ANCHOR", "2026:directed_anchor2026a"),
    ]
    assert [m.value for m in ProcessorChoice][:8] == [
        "aligner",
        "dieussaert",
        "snap",
        "network",
        "anchor",
        "topology",
        "directed-network",
        "directed-anchor",
    ]
    assert {s.id for s in registry.builtin_specs()} == {m.value for m in ProcessorID}


def test_every_builtin_processor_builds_and_resolves():
    for spec in registry.builtin_specs():
        pid = ProcessorID(spec.id)
        proc = build_processor(pid, ProcessorConfig())
        assert type(proc) is spec.resolve()
        assert resolve_processor_id(ProcessorChoice(spec.cli_name)) is pid
        assert resolve_processor_id(spec.cli_name) is pid


def test_docs_and_skills_mention_every_processor():
    guide = _read("docs", "processor-selection.qmd")
    algorithms = "".join(
        p.read_text(encoding="utf-8")
        for p in (ROOT / "docs" / "algorithms").glob("*.qmd")
    )
    mcp_skill = _read(".claude", "skills", "brdr-mcp-ops", "SKILL.md")
    usage_skill = _read(".claude", "skills", "brdr-usage", "SKILL.md")
    cli_doc = _read("docs", "cli.qmd")
    for spec in registry.builtin_specs():
        cls = spec.resolve().__name__
        assert cls in guide, f"processor-selection.qmd lacks {cls}"
        assert cls in usage_skill, f"brdr-usage skill lacks {cls}"
        assert spec.id in algorithms, f"docs/algorithms lacks id {spec.id}"
        assert (
            f"`{spec.cli_name}`" in mcp_skill
        ), f"brdr-mcp-ops skill lacks {spec.cli_name}"
        assert f"`{spec.cli_name}`" in cli_doc, f"cli.qmd lacks {spec.cli_name}"


# --- register_processor -----------------------------------------------------


class _CustomProcessor(BaseProcessor):
    processor_id = "test:custom2026a"

    def _process_core(self, *args, **kwargs):  # pragma: no cover - not run
        raise NotImplementedError


@pytest.fixture
def custom():
    spec = register_processor(_CustomProcessor, cli_name="my-custom")
    yield spec
    unregister_processor(spec.id)


def test_registered_processor_is_built_and_listed(custom):
    proc = build_processor("test:custom2026a")
    assert type(proc) is _CustomProcessor
    assert "my-custom" in [c.value for c in ProcessorChoice]
    assert resolve_processor_id("my-custom") == "test:custom2026a"
    assert ProcessorChoice("my-custom") is ProcessorChoice.my_custom
    assert resolve_processor_id(ProcessorChoice.my_custom) == "test:custom2026a"
    # Built-in enums are untouched.
    assert "test:custom2026a" not in {m.value for m in ProcessorID}


def test_unregister_removes_it_again():
    spec = register_processor(_CustomProcessor, cli_name="my-custom")
    unregister_processor(spec.id)
    assert "my-custom" not in [c.value for c in ProcessorChoice]
    with pytest.raises(ValueError, match="Unknown processor id"):
        build_processor("test:custom2026a")


def test_duplicate_id_or_name_is_rejected(custom):
    class Other(_CustomProcessor):
        processor_id = "test:other2026a"

    with pytest.raises(ValueError, match="already registered"):
        register_processor(Other, cli_name="another", processor_id="test:custom2026a")
    with pytest.raises(ValueError, match="already registered"):
        register_processor(Other, cli_name="my-custom")
    # built-ins are protected as well
    with pytest.raises(ValueError, match="already registered"):
        register_processor(Other, cli_name="snap")
    with pytest.raises(ValueError, match="already registered"):
        register_processor(Other, cli_name="x", processor_id=ProcessorID.SNAP.value)
    assert "another" not in [c.value for c in ProcessorChoice]


@pytest.mark.parametrize("bad", ["", "Has Space", "UPPER", "a/b"])
def test_invalid_cli_name_is_rejected(bad):
    with pytest.raises(ValueError, match="Invalid processor name"):
        register_processor(_CustomProcessor, cli_name=bad)


def test_builtin_cannot_be_unregistered():
    with pytest.raises(ValueError, match="cannot be unregistered"):
        unregister_processor(ProcessorID.SNAP)


def test_custom_processor_is_a_cli_choice():
    """A processor registered before the CLI app is imported is a
    ``--processor`` choice (fresh interpreter: the app builds its click choices
    at import time)."""
    pytest.importorskip("typer")
    code = (
        "from brdr.processor.registry import register_processor\n"
        "from brdr.processor import BaseProcessor\n"
        "class P(BaseProcessor):\n"
        "    processor_id = 'test:cli2026a'\n"
        "    def _process_core(self, *a, **k): raise NotImplementedError\n"
        "register_processor(P, cli_name='cli-custom')\n"
        "from typer.testing import CliRunner\n"
        "from brdr.cli.app import app\n"
        "out = CliRunner().invoke(app, ['align', '--help']).output\n"
        "assert 'cli-custom' in out, out\n"
        "print('OK')\n"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        cwd=ROOT,
    )
    assert proc.returncode == 0 and "OK" in proc.stdout, proc.stdout + proc.stderr
