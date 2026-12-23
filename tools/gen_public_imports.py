"""Generate ``tests/public_imports.json``: the public names of every brdr module.

The snapshot records, per module, the public (no leading underscore) names a
user can import from that module path today: top-level functions, classes,
assignments, names re-exported from other brdr modules, and ``__all__``.
Names that only come from third-party imports are not recorded. The modules
are read with ``ast``, so modules that need an optional extra are covered too.

``tests/test_public_imports.py`` fails when a recorded name is no longer
importable from its module (a move or split without a re-export). Adding names
is fine; regenerate the snapshot to record them.

Usage: ``python tools/gen_public_imports.py`` (``--check`` only compares).
"""

import ast
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PACKAGE = ROOT / "brdr"
SNAPSHOT = ROOT / "tests" / "public_imports.json"


def module_name(path: Path) -> str:
    parts = list(path.relative_to(ROOT).with_suffix("").parts)
    if parts[-1] == "__init__":
        parts.pop()
    return ".".join(parts)


def _targets(node: ast.AST):
    if isinstance(node, ast.Name):
        yield node.id
    elif isinstance(node, (ast.Tuple, ast.List)):
        for elt in node.elts:
            yield from _targets(elt)


def public_names(path: Path) -> list[str]:
    """The public names defined or re-exported from brdr in one module file."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    names: set[str] = set()
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            names.add(node.name)
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                names.update(_targets(target))
                if (
                    isinstance(target, ast.Name)
                    and target.id == "__all__"
                    and isinstance(node.value, (ast.List, ast.Tuple))
                ):
                    names.update(
                        e.value
                        for e in node.value.elts
                        if isinstance(e, ast.Constant) and isinstance(e.value, str)
                    )
        elif isinstance(node, ast.AnnAssign):
            names.update(_targets(node.target))
        elif isinstance(node, ast.ImportFrom):
            from_brdr = node.level > 0 or (node.module or "").split(".")[0] == "brdr"
            if from_brdr:
                names.update(a.asname or a.name for a in node.names)
    return sorted(n for n in names if not n.startswith("_") and n != "*")


def build_snapshot() -> dict[str, list[str]]:
    snapshot = {}
    for path in sorted(PACKAGE.rglob("*.py")):
        snapshot[module_name(path)] = public_names(path)
    return snapshot


def render(snapshot: dict[str, list[str]]) -> str:
    return json.dumps(snapshot, indent=1, sort_keys=True) + "\n"


def main(argv: list[str]) -> int:
    text = render(build_snapshot())
    if "--check" in argv:
        current = SNAPSHOT.read_text(encoding="utf-8") if SNAPSHOT.exists() else ""
        if current != text:
            print("tests/public_imports.json is out of date; run this tool")
            return 1
        return 0
    SNAPSHOT.write_text(text, encoding="utf-8")
    print(f"wrote {SNAPSHOT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
