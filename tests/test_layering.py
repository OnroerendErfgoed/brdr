"""Refactor safety net (#497, #454): module layering.

`brdr.processor` is the layer below `brdr.aligner`: processors never reference
the Aligner, only the Aligner calls hooks on them. The same holds for
`brdr.series_runner` (#503), the loop behind `Aligner.process`, and for the
strategy modules (#504): predictor, evaluator and descriptor see the Aligner
only through the protocols of `brdr.strategy_context`. Checked with `ast`, so
it also catches function-local and `TYPE_CHECKING` imports.
"""

import ast
from pathlib import Path

PROCESSOR_DIR = Path(__file__).resolve().parent.parent / "brdr" / "processor"
SERIES_RUNNER = Path(__file__).resolve().parent.parent / "brdr" / "series_runner.py"
BRDR_DIR = Path(__file__).resolve().parent.parent / "brdr"
STRATEGY_MODULES = [
    BRDR_DIR / name
    for name in (
        "predictor.py",
        "evaluator.py",
        "descriptor.py",
        "strategy_context.py",
        "result.py",
    )
]
ALIGNER_LAYER = {"brdr.aligner"}


def _imported_modules(path: Path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield alias.name
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                # relative import inside brdr/processor: resolve against brdr.processor
                base = "brdr.processor".split(".")[: -(node.level - 1) or None]
                yield ".".join(base + ([node.module] if node.module else []))
            else:
                yield node.module or ""
                # `from brdr import aligner`
                for alias in node.names:
                    yield f"{node.module}.{alias.name}"


def test_processor_modules_exist():
    assert len(list(PROCESSOR_DIR.rglob("*.py"))) >= 8


def test_processor_package_does_not_import_the_aligner():
    offenders = {
        f"{path.relative_to(PROCESSOR_DIR.parent.parent)}: {name}"
        for path in PROCESSOR_DIR.rglob("*.py")
        for name in _imported_modules(path)
        if name in ALIGNER_LAYER
    }
    assert not offenders, sorted(offenders)


def test_series_runner_does_not_import_the_aligner():
    """#503: the runner behind `Aligner.process` is below the Aligner."""
    assert SERIES_RUNNER.exists()
    assert not set(_imported_modules(SERIES_RUNNER)) & ALIGNER_LAYER


def test_strategy_modules_do_not_import_the_aligner():
    """#504: strategies depend on `brdr.strategy_context`, not on the Aligner."""
    for path in STRATEGY_MODULES:
        assert path.exists(), path
        assert not set(_imported_modules(path)) & ALIGNER_LAYER, path.name


def test_the_check_detects_an_aligner_import(tmp_path):
    # The layering test must be able to fail.
    bad = tmp_path / "bad.py"
    bad.write_text(
        "from typing import TYPE_CHECKING\n"
        "if TYPE_CHECKING:\n    from brdr.aligner import Aligner\n"
        "def f():\n    import brdr.aligner\n",
        encoding="utf-8",
    )
    assert set(_imported_modules(bad)) & ALIGNER_LAYER
