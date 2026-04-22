from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class Chemical:
    id: int
    inchi: str
    name: str


@dataclass(frozen=True)
class Reaction:
    id: int
    substrates: frozenset[Chemical]
    products: frozenset[Chemical]


@dataclass
class HyperGraph:
    chemical_to_shell: dict[Chemical, int]
    reaction_to_shell: dict[Reaction, int]


def normalize_name(name: str) -> str:
    return " ".join(str(name).strip().lower().split())


def load_chemicals(path: Path) -> dict[int, Chemical]:
    df = pd.read_csv(path, sep="\t", encoding="ISO-8859-1")
    chemicals: dict[int, Chemical] = {}
    for _, row in df.iterrows():
        chem_id = int(row["id"])
        chemicals[chem_id] = Chemical(
            id=chem_id,
            inchi=str(row["inchi"]).replace('"', "").strip(),
            name=str(row["name"]).strip(),
        )
    return chemicals


def load_reactions(path: Path, chemicals: dict[int, Chemical]) -> dict[int, Reaction]:
    df = pd.read_csv(path, sep="\t", encoding="ISO-8859-1")
    reactions: dict[int, Reaction] = {}
    for _, row in df.iterrows():
        rxn_id = int(row["rxnid"])
        substrate_ids = map(int, str(row["substrates"]).split())
        product_ids = map(int, str(row["products"]).split())
        substrates = frozenset(chemicals[cid] for cid in substrate_ids if cid in chemicals)
        products = frozenset(chemicals[cid] for cid in product_ids if cid in chemicals)
        reactions[rxn_id] = Reaction(id=rxn_id, substrates=substrates, products=products)
    return reactions


def load_seed_metabolites(path: Path, chemicals: dict[int, Chemical]) -> set[Chemical]:
    table = pd.read_csv(path, sep="\t", encoding="ISO-8859-1")
    if "name" in table.columns:
        table = table[table["name"].astype(str).str.lower() != "name"]
    table["name_norm"] = table["name"].fillna("").map(normalize_name)
    table["inchi_norm"] = (
        table["inchi"].fillna("").astype(str)
        .str.replace('"', "", regex=False)
        .str.strip()
    )
    name_set = set(table["name_norm"])
    inchi_set = {x for x in table["inchi_norm"] if x}

    matched: set[Chemical] = set()
    for chem in chemicals.values():
        if normalize_name(chem.name) in name_set or chem.inchi in inchi_set:
            matched.add(chem)
    return matched


def synthesize(
    all_reactions: list[Reaction],
    seed_metabolites: set[Chemical],
) -> HyperGraph:
    chemical_to_shell: dict[Chemical, int] = {chem: 0 for chem in seed_metabolites}
    reaction_to_shell: dict[Reaction, int] = {}
    current_shell = 0
    expanded = True

    while expanded:
        current_shell += 1
        expanded = False
        for reaction in all_reactions:
            if reaction in reaction_to_shell:
                continue
            if all(s in chemical_to_shell for s in reaction.substrates):
                reaction_to_shell[reaction] = current_shell
                expanded = True
                for product in reaction.products:
                    if product not in chemical_to_shell:
                        chemical_to_shell[product] = current_shell

    return HyperGraph(
        chemical_to_shell=chemical_to_shell,
        reaction_to_shell=reaction_to_shell,
    )
