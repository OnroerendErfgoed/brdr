"""Copy the repo's Claude Code skills into the installable plugin.

``.claude/skills/`` is the source of truth (Claude Code finds it when working
in this repository). ``plugins/brdr/skills/`` is a generated copy, because a
marketplace plugin is installed from its own folder and cannot reach outside
it. ``tests/test_claude_plugin.py`` fails when the copy is out of date.

Usage: ``python tools/sync_claude_skills.py`` (``--check`` only compares).
"""

import filecmp
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / ".claude" / "skills"
TARGET = ROOT / "plugins" / "brdr" / "skills"


def differences(source: Path = SOURCE, target: Path = TARGET) -> list[str]:
    """Return the relative paths that differ between source and target."""
    src = sorted(p.relative_to(source) for p in source.rglob("*") if p.is_file())
    dst = sorted(p.relative_to(target) for p in target.rglob("*") if p.is_file())
    diff = [str(p) for p in set(src) ^ set(dst)]
    for rel in set(src) & set(dst):
        if not filecmp.cmp(source / rel, target / rel, shallow=False):
            diff.append(str(rel))
    return sorted(diff)


def main(argv: list[str]) -> int:
    if "--check" in argv:
        diff = differences()
        if diff:
            print("Out of sync:", ", ".join(diff))
            return 1
        return 0
    if TARGET.exists():
        shutil.rmtree(TARGET)
    shutil.copytree(SOURCE, TARGET)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
