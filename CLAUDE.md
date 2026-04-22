# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Package management

This project uses `uv`. To install dependencies:

```bash
uv sync
```

To run the project:

```bash
uv run main.py
```

To add a dependency:

```bash
uv add <package>
```

## Project context

This is a BioE 134/234 final project that ports a Jupyter notebook (`BioE134_234_L2_Synthesis.ipynb`) into an MCP server.

The notebook implements a **synthesis hypergraph** — a shell-by-shell BFS expansion over a biochemical reaction network. Starting from a seed set of ~81 metabolites (shell 0), it repeatedly enables any reaction whose substrates are all reachable, and assigns newly produced compounds to the current shell. The result is a `HyperGraph` mapping each reachable compound and reaction to its shell number.

### Core data model (from the notebook)

- `Chemical(id, inchi, name)` — a compound
- `Reaction(id, substrates: frozenset[Chemical], products: frozenset[Chemical])` — a reaction
- `HyperGraph(chemical_to_shell: dict[Chemical, int], reaction_to_shell: dict[Reaction, int])` — the expansion result

### Input data files (tab-separated, ISO-8859-1)

- `good_chems.txt` — 9,361 chemicals with columns `id`, `inchi`, `name`
- `good_reactions.txt` — 18,682 reactions with columns `rxnid`, `substrates` (space-separated IDs), `products` (space-separated IDs)
- `minimal_metabolites.txt` / `ubiquitous_metabolites.txt` — seed metabolite tables matched by exact InChI or normalized name

### Key algorithm (`synthesize`)

Wavefront BFS: each shell fires all reactions whose substrates are fully reachable, adds their products, then repeats until quiescent. Converges in 12 shells, reaching 4,174 of 9,361 compounds (44.6%) and 11,480 reactions.
