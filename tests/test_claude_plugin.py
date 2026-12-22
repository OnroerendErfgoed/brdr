"""Tests for the installable Claude Code plugin (issue #409)."""

import json
import re
import sys
from pathlib import Path

import tomllib

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import sync_claude_skills  # noqa: E402

PLUGIN = ROOT / "plugins" / "brdr"


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def test_plugin_skills_match_repo_skills():
    """The plugin ships the same skills as `.claude/skills/` (one source)."""
    assert (
        sync_claude_skills.differences() == []
    ), "run `python tools/sync_claude_skills.py`"
    names = {p.parent.name for p in (PLUGIN / "skills").glob("*/SKILL.md")}
    assert names == {"brdr-usage", "brdr-mcp-ops"}


def test_marketplace_points_at_plugin():
    market = _json(ROOT / ".claude-plugin" / "marketplace.json")
    plugin = _json(PLUGIN / ".claude-plugin" / "plugin.json")
    (entry,) = market["plugins"]
    assert entry["name"] == plugin["name"] == "brdr"
    assert (ROOT / entry["source"] / ".claude-plugin" / "plugin.json").is_file()


def test_plugin_version_follows_package_version():
    """Regression #409: plugin/marketplace versions must not lag the release."""
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    version = pyproject["project"]["version"]
    market = _json(ROOT / ".claude-plugin" / "marketplace.json")
    assert _json(PLUGIN / ".claude-plugin" / "plugin.json")["version"] == version
    assert market["plugins"][0]["version"] == version


def test_plugin_mcp_config_matches_entry_point():
    """The bundled server command must start an existing script of an extra."""
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    server = _json(PLUGIN / ".mcp.json")["mcpServers"]["brdr"]
    args = server["args"]
    spec, script = args[args.index("--from") + 1], args[-1]
    extra = re.fullmatch(r"brdr\[(\w+)\]", spec).group(1)
    assert extra in pyproject["project"]["optional-dependencies"]
    assert script in pyproject["project"]["scripts"]
