# brdr plugin for Claude Code

Makes Claude Code use [brdr](https://github.com/OnroerendErfgoed/brdr) when you
ask it to align geometries to reference borders (GRB, cadastral parcels, OSM,
...), instead of writing ad-hoc snapping code.

It contains:

- skill `brdr-usage`: how to write correct brdr Python code (loaders,
  processors, process/predict/evaluate, export);
- skill `brdr-mcp-ops`: how to operate the `brdr` MCP tools;
- the `brdr` MCP server, started with `uvx --from "brdr[mcp]" brdr-mcp`
  (needs [uv](https://docs.astral.sh/uv/); no project virtualenv).

Install and usage: <https://onroerenderfgoed.github.io/brdr/claude-code.html>

```text
/plugin marketplace add OnroerendErfgoed/brdr
/plugin install brdr@brdr
```

The skills here are generated from `.claude/skills/` in the repository
(`python tools/sync_claude_skills.py`); do not edit them in this folder.
