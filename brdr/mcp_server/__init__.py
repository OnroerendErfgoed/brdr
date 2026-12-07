"""MCP (Model Context Protocol) server for `brdr` (optional `brdr[mcp]` extra).

Importing this package does not import the `mcp` SDK; that only happens
inside `brdr.mcp_server.server`, which is only reached via the `brdr-mcp`
console script or an explicit `import brdr.mcp_server.server`. Plain
`pip install brdr` therefore never requires the `mcp` extra to be installed.
"""
