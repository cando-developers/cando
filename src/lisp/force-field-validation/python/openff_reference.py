"""OpenFF reference for Cando SMIRNOFF exports. No matching rules are reimplemented."""

from collections import defaultdict
from hashlib import sha256
from pathlib import Path

from openff.interchange.smirnoff._valence import (
    SMIRNOFFImproperTorsionCollection,
    SMIRNOFFProperTorsionCollection,
)
from openff.toolkit import ForceField, Molecule
from openff.units import unit
from rdkit import Chem

PROPER, IMPROPER = "ProperTorsions", "ImproperTorsions"
ARITY = {"Bonds": 2, "Angles": 3, PROPER: 4, IMPROPER: 4, "vdW": 1, "Pair": 2}
DEFAULT_DIR = Path.home() / "common-lisp/tlt/open-force-field/data/smirnoff"
KCAL = unit.kilocalorie_per_mole
ANG = unit.angstrom


def load_fields(paths):
    ff = ForceField(str(paths[0]))
    if len(paths) > 1:
        ff.parse_sources([str(p) for p in paths[1:]])
    hashes = {str(p): sha256(p.read_bytes()).hexdigest() for p in paths}
    if ff["vdW"].combining_rules != "Lorentz-Berthelot":
        raise ValueError("Pair check requires Lorentz-Berthelot combining rules")
    return ff, hashes


def site(kind, ids):
    """Use the tagged center plus neighbors for grouping only, preserving raw order separately."""
    if kind == IMPROPER:
        a, b, c, d = ids
        return (b, *sorted((a, c, d)))
    return min(tuple(ids), tuple(reversed(ids)))


def molecule(atoms, edges):
    graph = Chem.RWMol()
    for i, _, _, _, element, charge, *_ in atoms:
        atom = Chem.Atom(element.capitalize())
        atom.SetFormalCharge(charge)
        atom.SetNoImplicit(True)
        if graph.AddAtom(atom) != i:
            raise ValueError("Non-contiguous atom index")
    orders = {
        1: Chem.BondType.SINGLE,
        2: Chem.BondType.DOUBLE,
        3: Chem.BondType.TRIPLE,
        "ar": Chem.BondType.AROMATIC,
    }
    for a, b, order in edges:
        graph.AddBond(a, b, orders[order])
    rd = graph.GetMol()
    Chem.SanitizeMol(rd)
    if len(Chem.GetMolFrags(rd)) != 1:
        raise ValueError("Expected one connected molecule")
    # No inference from coordinates. The supported OFFXML files do not type
    # by stereochemistry. Keep the original stereo annotations in the export.
    mol = Molecule.from_rdkit(
        rd, hydrogens_are_explicit=True, allow_undefined_stereo=True
    )
    if mol.n_atoms != len(atoms) or mol.n_bonds != len(edges):
        raise ValueError("Graph changed during OpenFF import")
    for i, _, _, _, element, charge, *_ in atoms:
        a = mol.atoms[i]
        if a.symbol != element.capitalize() or a.formal_charge.m != charge:
            raise ValueError(f"Atom identity or formal charge changed at {i}")
    for a, b, order in edges:
        bond = mol.get_bond_between(a, b)
        if (order == "ar" and not bond.is_aromatic) or (
            not bond.is_aromatic and bond.bond_order != order
        ):
            raise ValueError(f"Bond order changed at {a},{b}")
    return mol, Chem.GetDistanceMatrix(rd)


def label(p):
    return (p.id, p.smirks)


def matches(mol, ff, kind, key):
    return [
        label(p)
        for p in ff[kind].parameters
        if any(
            site(kind, hit) == key for hit in mol.chemical_environment_matches(p.smirks)
        )
    ]


def reference(mol, ff):
    top = mol.to_topology()
    labels = ff.label_molecules(top)[0]
    rules = {}
    data = defaultdict(list)
    for kind in ("Bonds", "Angles", PROPER, IMPROPER, "vdW"):
        for ids, p in labels[kind].items():
            key = kind, site(kind, ids)
            rules[key] = label(p)
            if kind == "Bonds":
                vals = p.length.m_as(ANG), p.k.m_as(KCAL / ANG**2)
            elif kind == "Angles":
                vals = p.angle.m_as(unit.degree), p.k.m_as(KCAL / unit.radian**2)
            elif kind == "vdW":
                vals = p.rmin_half.m_as(ANG), p.epsilon.m_as(KCAL)
            else:
                continue
            data[key].append((tuple(ids), tuple(map(float, vals))))
    # Interchange resolves explicit and auto idivf and expands improper permutations.
    for kind, cls in (
        (PROPER, SMIRNOFFProperTorsionCollection),
        (IMPROPER, SMIRNOFFImproperTorsionCollection),
    ):
        col = cls.create(ff[kind], top)
        for topkey, potkey in col.key_map.items():
            ids = tuple(topkey.atom_indices)
            p = col.potentials[potkey].parameters
            div = float(p["idivf"].m)
            vals = (
                int(p["periodicity"].m),
                float(p["phase"].m_as(unit.degree)),
                float(p["k"].m_as(KCAL)) / div,
            )
            # Interchange outputs center first. Toolkit labels use mapped atom 2.
            key = (ids[0], *sorted(ids[1:])) if kind == IMPROPER else site(kind, ids)
            if rules[kind, key][1] != potkey.id:
                raise ValueError(f"Toolkit and Interchange labels differ at {ids}")
            data[kind, key].append((ids, vals))
    if data.keys() != rules.keys():
        raise ValueError("Not all OpenFF assignments were materialized")
    constraints = [list(k) for k in labels.get("Constraints", {})]
    return data, rules, constraints
