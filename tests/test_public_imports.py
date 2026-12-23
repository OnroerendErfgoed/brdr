"""Refactor safety net (#497, #454): public import paths must keep working.

`tests/public_imports.json` lists the public names of every brdr module (made
by `tools/gen_public_imports.py`). Moving or splitting a module must keep the
old path importable, for example through a re-exporting facade. Adding a name
is fine; a removal fails here until the old path is restored or the removal is
a deliberate, documented deprecation (then regenerate the snapshot).
"""

import importlib
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import gen_public_imports  # noqa: E402

SNAPSHOT = json.loads(gen_public_imports.SNAPSHOT.read_text(encoding="utf-8"))


@pytest.mark.parametrize("module_name", sorted(SNAPSHOT))
def test_recorded_public_names_are_still_importable(module_name):
    try:
        module = importlib.import_module(module_name)
    except ImportError as exc:
        if exc.name and not exc.name.startswith("brdr"):
            pytest.skip(f"optional dependency missing: {exc.name}")
        raise
    missing = [name for name in SNAPSHOT[module_name] if not hasattr(module, name)]
    assert not missing, (
        f"{module_name} no longer provides {missing}; keep the old import path "
        "working (facade) or regenerate the snapshot for a deliberate removal"
    )


def test_snapshot_covers_the_core_modules():
    # Guards the snapshot itself: an empty or truncated file would pass the
    # test above for every module.
    assert "Aligner" in SNAPSHOT["brdr.aligner"]
    assert "safe_unary_union" in SNAPSHOT["brdr.geometry_utils"]
    assert "NetworkGeometryProcessor" in SNAPSHOT["brdr.processor"]
    assert "brdr.graph_utils" in SNAPSHOT


def test_snapshot_lists_every_module_file():
    # A new module must be recorded (run tools/gen_public_imports.py) so a
    # later move of it is protected too.
    assert set(gen_public_imports.build_snapshot()) <= set(SNAPSHOT), (
        "new brdr modules are not in tests/public_imports.json; "
        "run `python tools/gen_public_imports.py`"
    )
