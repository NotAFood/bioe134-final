from collections import Counter
from pathlib import Path

from mcp.server.fastmcp import FastMCP

from .hypergraph import (
    Chemical,
    HyperGraph,
    Reaction,
    load_chemicals,
    load_reactions,
    load_seed_metabolites,
    normalize_name,
    synthesize,
)

DATA_DIR = Path(__file__).parent / "data"

# --- load once at startup ---

_chemicals = load_chemicals(DATA_DIR / "good_chems.txt")
_reactions_list = list(load_reactions(DATA_DIR / "good_reactions.txt", _chemicals).values())

_seed = load_seed_metabolites(DATA_DIR / "minimal_metabolites.txt", _chemicals) | load_seed_metabolites(
    DATA_DIR / "ubiquitous_metabolites.txt", _chemicals
)
_default_hg = synthesize(_reactions_list, _seed)

# --- reverse indices ---

_name_index: dict[str, list[Chemical]] = {}
for _chem in _chemicals.values():
    _name_index.setdefault(normalize_name(_chem.name), []).append(_chem)

_inchi_index: dict[str, list[Chemical]] = {}
for _chem in _chemicals.values():
    _inchi_index.setdefault(_chem.inchi, []).append(_chem)

_producing: dict[int, list[Reaction]] = {}
_consuming: dict[int, list[Reaction]] = {}
for _rxn in _reactions_list:
    for _p in _rxn.products:
        _producing.setdefault(_p.id, []).append(_rxn)
    for _s in _rxn.substrates:
        _consuming.setdefault(_s.id, []).append(_rxn)


# --- helpers ---

def _resolve(name: str) -> list[Chemical]:
    by_name = _name_index.get(normalize_name(name), [])
    by_inchi = _inchi_index.get(name.strip(), [])
    seen = {c.id for c in by_name}
    return by_name + [c for c in by_inchi if c.id not in seen]


def _fmt_reaction(rxn: Reaction, hg: HyperGraph | None = None) -> dict:
    hg = hg or _default_hg
    return {
        "reaction_id": rxn.id,
        "shell": hg.reaction_to_shell.get(rxn),
        "substrates": sorted(s.name for s in rxn.substrates),
        "products": sorted(p.name for p in rxn.products),
    }


# --- MCP server ---

mcp = FastMCP("synthesis_mcp")


@mcp.tool()
def synthesize_from_seeds(seed_names: list[str]) -> dict:
    """
    Run the synthesis BFS from a custom seed set and return shell-by-shell statistics.
    Seeds are matched by normalized compound name or exact InChI string.
    """
    matched: set[Chemical] = set()
    unmatched: list[str] = []
    for name in seed_names:
        chems = _resolve(name)
        if chems:
            matched.update(chems)
        else:
            unmatched.append(name)

    hg = synthesize(_reactions_list, matched)
    compounds_per_shell = Counter(hg.chemical_to_shell.values())
    reactions_per_shell = Counter(hg.reaction_to_shell.values())

    return {
        "seeds_matched": len(matched),
        "seeds_unmatched": unmatched,
        "shells_completed": max(hg.chemical_to_shell.values(), default=0),
        "compounds_reached": len(hg.chemical_to_shell),
        "reactions_enabled": len(hg.reaction_to_shell),
        "compounds_per_shell": {str(k): v for k, v in sorted(compounds_per_shell.items())},
        "reactions_per_shell": {str(k): v for k, v in sorted(reactions_per_shell.items())},
    }


@mcp.tool()
def get_compound_shell(name: str) -> dict:
    """
    Look up the shell number of a compound in the default hypergraph (standard seed set).
    Returns all matching compounds since the same name can map to multiple chemicals.
    """
    matches = _resolve(name)
    return {
        "matches": [
            {
                "chemical_id": c.id,
                "name": c.name,
                "shell": _default_hg.chemical_to_shell.get(c),
                "inchi": c.inchi,
            }
            for c in matches
        ]
    }


@mcp.tool()
def get_compounds_at_shell(shell: int) -> dict:
    """
    List all compounds first reachable at a given shell in the default hypergraph.
    Shell 0 is the seed set.
    """
    compounds = [
        {"chemical_id": c.id, "name": c.name, "inchi": c.inchi}
        for c, s in _default_hg.chemical_to_shell.items()
        if s == shell
    ]
    return {
        "shell": shell,
        "count": len(compounds),
        "compounds": sorted(compounds, key=lambda x: x["name"]),
    }


@mcp.tool()
def get_reactions_producing(name: str) -> dict:
    """
    Find all reactions in the dataset that produce a named compound.
    shell=null means the reaction is not enabled in the default hypergraph.
    """
    chems = _resolve(name)
    if not chems:
        return {"error": f"No compound found matching '{name}'", "reactions": []}

    seen: set[int] = set()
    results = []
    for c in chems:
        for rxn in _producing.get(c.id, []):
            if rxn.id not in seen:
                seen.add(rxn.id)
                results.append(_fmt_reaction(rxn))

    results.sort(key=lambda r: (r["shell"] is None, r["shell"]))
    return {"compound": name, "reaction_count": len(results), "reactions": results}


@mcp.tool()
def get_reactions_consuming(name: str) -> dict:
    """
    Find all reactions in the dataset that consume a named compound as a substrate.
    shell=null means the reaction is not enabled in the default hypergraph.
    """
    chems = _resolve(name)
    if not chems:
        return {"error": f"No compound found matching '{name}'", "reactions": []}

    seen: set[int] = set()
    results = []
    for c in chems:
        for rxn in _consuming.get(c.id, []):
            if rxn.id not in seen:
                seen.add(rxn.id)
                results.append(_fmt_reaction(rxn))

    results.sort(key=lambda r: (r["shell"] is None, r["shell"]))
    return {"compound": name, "reaction_count": len(results), "reactions": results}


@mcp.tool()
def search_compounds(query: str, limit: int = 20) -> dict:
    """
    Substring search over compound names. Results sorted by shell (reachable first).
    """
    q = query.lower()
    results = [
        {
            "chemical_id": c.id,
            "name": c.name,
            "shell": _default_hg.chemical_to_shell.get(c),
            "inchi": c.inchi,
        }
        for c in _chemicals.values()
        if q in c.name.lower()
    ]
    results.sort(key=lambda x: (x["shell"] is None, x["shell"], x["name"]))
    return {"query": query, "total_matches": len(results), "results": results[:limit]}


def run() -> None:
    mcp.run()


if __name__ == "__main__":
    run()
