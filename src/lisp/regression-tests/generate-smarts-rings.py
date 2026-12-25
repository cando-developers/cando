"""Regenerate data/smarts-rings.sexp with RDKit. Run from regression-tests."""
from pathlib import Path
from rdkit import Chem, rdBase

# First five atoms of pro4 are CG, CB, CA, NA, CD. CG is spiro and CA-NA
# is shared with a second six-membered ring. Keep both carbonyl pairs.
CASES = {
    "acyclic": "CCC",
    "linked": "CC1CCCC1C1CCCCC1",
    "spiro": "C1CCC2(C1)CCCCC2",
    "fused": "C1CCC2C1CCCC2",
    "bridged": "C1CC2CCC1C2",
    "pro4": "C12(CC3N(C1)C(=O)CNC3=O)NC(=O)CNC2=O",
}
QUERIES = [f"[*;{p}:1]" for p in
           "r r0 r1 r5 r6 x x0 x1 x2 x3 x4 R0 R1 R2".split()]
QUERIES += [
    "[*;r6:1]~;@[*;r5:2]~;@[*;r5;x2:3]",             # OpenFF a13
    "[*;r5:1]1@[*;r5:2]@[*;r5:3]@[*;r5]@[*;r5]~1",  # OpenFF a41
]


def matches(mol, query):
    pattern = Chem.MolFromSmarts(query)
    indices = [a.GetIdx() for a in sorted(pattern.GetAtoms(),
               key=lambda a: a.GetAtomMapNum()) if a.GetAtomMapNum()]
    return sorted({tuple(hit[i] for i in indices)
                   for hit in mol.GetSubstructMatches(pattern, uniquify=False)})


def sexp(values):
    return "(" + " ".join(map(str, values)) + ")"


def generate():
    yield f";; RDKit {rdBase.rdkitVersion} via generate-smarts-rings.py. Atom indices start at zero."
    yield "("
    for name, smiles in CASES.items():
        mol = Chem.MolFromSmiles(smiles)
        elements = sexp(":" + a.GetSymbol() for a in mol.GetAtoms())
        bonds = sexp(sexp([b.GetBeginAtomIdx(), b.GetEndAtomIdx(),
                           ":" + str(b.GetBondType()).lower() + "-bond"])
                     for b in mol.GetBonds())
        yield f' ("{name}" {elements}\n  {bonds}'
        for query in QUERIES:
            hits = matches(mol, query)
            yield f'  ("{query}" {sexp(map(sexp, hits))})'
        yield " )"
    yield ")"


if __name__ == "__main__":
    Path("data/smarts-rings.sexp").write_text("\n".join(generate()) + "\n")
