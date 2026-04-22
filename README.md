# synthesis_mcp

An MCP server for exploring biochemical synthesis reachability. Starting from a seed set of metabolites, it computes which compounds can be synthesized shell by shell — where each shell represents one additional reaction step from the previous frontier.

Built on the reaction and chemical databases from ``artifacts/BioE134_234_L2_Synthesis.ipynb`` from <jcanderson@berkeley.edu>

## How it works

The server loads ~9,400 chemicals and ~18,700 reactions at startup and runs a wavefront BFS over the reaction network. Starting from the default seed set (81 ubiquitous metabolites), 4,174 compounds become reachable across 12 shells. All static query tools run against this pre-built hypergraph. Custom seed expansions rerun the BFS on demand.

## Installation

Requires Python 3.12+ and [uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/NotAFood/synthesis-mcp
cd synthesis-mcp
uv sync
```

## Running

```bash
uv run synthesis_mcp
# or
uv run python -m synthesis_mcp
```

## Claude Desktop configuration

Add to `~/Library/Application Support/Claude/claude_desktop_config.json`:

```json
{
  "mcpServers": {
    "synthesis_mcp": {
      "command": "uv",
      "args": ["run", "synthesis_mcp"],
      "cwd": "/path/to/synthesis-mcp"
    }
  }
}
```

## Tools

| Tool | Description |
|------|-------------|
| `search_compounds` | Substring search over compound names |
| `get_compound_shell` | Shell number for a named compound in the default hypergraph |
| `get_compounds_at_shell` | All compounds first reachable at a given shell |
| `get_reactions_producing` | All reactions that produce a named compound |
| `get_reactions_consuming` | All reactions that consume a named compound as a substrate |
| `synthesize_from_seeds` | Run the full BFS from a custom seed set and return shell-by-shell statistics |

Compounds are matched by normalized name or exact InChI string. A `shell: null` in reaction results means the reaction is in the dataset but not enabled in the default hypergraph.
