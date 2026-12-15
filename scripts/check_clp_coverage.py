"""Roadmap steps 4.3-4.4: which of our 62 ions can CL&P (il.ff) describe, and what is missing for the others?

CL&P looks up bonded terms (bonds, angles, proper torsions) by the base atom type (second column of ATOMS in
il.ff: CT, NA, OH, ...), and takes charges from the specific type. So for every ion (SMILES from
baselines/inputs/ions.csv) this script
  1. assigns CL&P base types from the structure (rules below, one per chemical family in il.ff);
  2. lists every bond, angle and proper torsion of the ion and looks each up in il.ff (either direction);
  3. reports atoms with no CL&P type and the missing bonded terms.
Impropers are not checked (CL&P uses them only to keep rings and carbonyl/sulfonyl centres planar; the ring and
carboxylate ones exist for every covered family). Whether a published charge set exists is a separate question:
column `charges` says if the ion is a CL&P ion (a file in the CL&P repository, or the same family with a different
alkyl length), assembled from published fragments (charges must be rebalanced), or new.

Output: calculations/md_forcefield/clp_coverage.csv (one row per ion, with the data it carries)

Run from the repository root (needs RDKit; il.ff from github.com/paduagroup/clandp, path as argument):
    python scripts/check_clp_coverage.py <path to il.ff>
"""
import os
import sys
from itertools import combinations

import pandas as pd
from rdkit import Chem

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IONS = os.path.join(ROOT, "baselines", "inputs", "ions.csv")
DATA = os.path.join(ROOT, "baselines", "inputs", "data.csv")
OUT = os.path.join(ROOT, "calculations", "md_forcefield", "clp_coverage.csv")

# Ions whose SMILES is a resonance form the rules below do not read (CL&P has a file for each): typed by hand.
DIRECT = {"[C(CN)3]": "CCN3.xyz (tricyanomethanide)", "[SCN]": "SCN.zmat", "[NO3]": "nitrate family"}

# How each ion's charges would be obtained (checked by hand against the CL&P repository and il.ff families).
CHARGES = {
    # CL&P ion files or the same family with another alkyl length: published charges
    "published": ["[Tf2N]", "[BF4]", "[PF6]", "[C(CN)3]", "[TfO]", "[DCA]", "[SCN]", "[MeSO4]", "[BETA]", "[EtSO4]",
                  "[MeSO3]", "[NO3]", "[TFA]", "[FSA]", "[TOS]", "[BMIM]", "[EMIM]", "[HMIM]", "[OMIM]", "[BMPYR]",
                  "[BMMIM]", "[C3MPYR]", "[C4PY]", "[HOC2MIM]", "[HMPYR]", "[DMIM]", "[N4,1,1,1]", "[C5MPYR]",
                  "[C7MIM]", "[C5MIM]", "[BBIM]", "[OMPYR]", "[PMIM]", "[C7MPYR]", "[MMIM]", "[N2,1,1,3]",
                  "[N1,4,4,4]", "[C8F13MIM]", "[P2,4,4,4]", "[NMIM]", "[N6,1,1,1]", "[deme]", "[P1,4,4,4]"],
    # cholinium charges are in CL&P's des.ff (deep eutectic solvents), not il.ff
    "published (des.ff)": ["[N1,1,1,2-OH]"],
    # built from published CL&P fragments; the fragment charges must be rebalanced to an integer total
    "fragments": ["[MDEGSO4]", "[NfO]", "[C3F7CO2]", "[HOC3MIM]", "[HMPY]", "[PMPY]", "[C4MPY]", "[HOEPY]",
                  "[COCMPYR]", "[PMPip]", "[thma]"],
}


def read_ff(path):
    """Base type of every CL&P type, and the sets of bonded terms (as base-type tuples) in il.ff."""
    base, terms, sec = {}, {"BONDS": set(), "ANGLES": set(), "DIHEDRALS": set()}, None
    for line in open(path):
        s = line.split("#")[0].split()
        if not s:
            continue
        if s[0] in ("ATOMS", "BONDS", "ANGLES", "DIHEDRALS", "IMPROPER"):
            sec = s[0]
            continue
        if sec == "ATOMS":
            base[s[0]] = s[1]
        elif sec in terms:
            n = {"BONDS": 2, "ANGLES": 3, "DIHEDRALS": 4}[sec]
            terms[sec].add(tuple(s[:n]))
    return base, terms


def base_type(a):
    """CL&P base type of an RDKit atom (molecule with explicit H), or None if no il.ff family covers it."""
    el, nbrs = a.GetSymbol(), a.GetNeighbors()
    ns = [n.GetSymbol() for n in nbrs]
    if el == "H":
        n = nbrs[0]
        return {"O": "HO", "N": "HN"}.get(n.GetSymbol(), "HA" if n.GetIsAromatic() else "HC")
    if el == "C":
        if a.GetIsAromatic():
            if a.IsInRingSize(5):
                return "CR" if ns.count("N") == 2 else "CW"
            return "CA"
        if any(b.GetBondType() == Chem.BondType.TRIPLE for b in a.GetBonds()):
            other = [n for n in nbrs if n.GetSymbol() != "N"]
            if other and other[0].GetSymbol() == "N":
                return "CZ"
            return "CZ" if not other else ("CN" if other[0].GetSymbol() == "C" else None)  # nitrile on B: none
        if "F" in ns:
            return "CF"
        if ns.count("O") == 2 and any(b.GetBondType() == Chem.BondType.DOUBLE for b in a.GetBonds()):
            return "CO"  # carboxylate
        if a.GetFormalCharge() == -1:
            return None  # carbanion (methide)
        if a.GetHybridization() == Chem.HybridizationType.SP2:
            return None  # alkene carbon (allyl): OPLS-AA CM, not in il.ff
        return "CT"
    if el == "N":
        if a.GetIsAromatic():
            return "NA"
        if a.GetFormalCharge() == 1 and a.GetDegree() == 4:
            return "NT"
        if ns.count("S") == 2:
            return "NB"
        if any(b.GetBondType() == Chem.BondType.TRIPLE for b in a.GetBonds()):
            return "NZ"
        if ns.count("C") == 2 and a.GetFormalCharge() == -1:
            return "N3"
        if ns.count("O") == 3:
            return "NO"
        return None
    if el == "O":
        if "H" in ns and "S" in ns:
            return None  # S-O-H (hydrogen sulfate): not in il.ff
        if "H" in ns:
            return "OH"
        if ns == ["P"] or "P" in ns:
            return None  # phosphate: not in il.ff
        if ns.count("C") == 2:
            return "OY"
        if ns.count("C") == 1 and "S" in ns:
            return "OC"  # sulfate ester oxygen
        if ns == ["S"]:
            return "OB" if sulfonyl_family(nbrs[0]) == "SB" else "OS"
        if ns == ["C"]:
            return "O2"
        if ns == ["N"]:
            return "ON"
        return None
    if el == "S":
        if a.GetFormalCharge() == 1:
            return None  # sulfonium
        if a.GetDegree() == 1:
            return "SK"
        return sulfonyl_family(a)
    if el == "F":
        n = nbrs[0]
        if n.GetSymbol() == "S":
            return "FB"
        if n.GetSymbol() == "C" and "S" in [m.GetSymbol() for m in n.GetNeighbors()]:
            return "FB"  # CF3/CF2 bonded to a sulfonyl S (triflate, Tf2N, BETI)
        return "F"
    if el == "B":
        return "B" if set(ns) == {"F"} else None  # tetracyanoborate: no B-C terms
    if el == "P":
        if set(ns) == {"F"}:
            return "P"
        if a.GetFormalCharge() == 1 and set(ns) == {"C"}:
            return "PT"
        return None  # phosphate
    return None


def sulfonyl_family(s):
    """SB (perfluoroalkyl sulfonyl, sulfonylamide: Tf2N, TfO, FSI, BETI) or SO (alkyl sulfate and sulfonate)."""
    ns = [n for n in s.GetNeighbors() if n.GetSymbol() != "O" or n.GetDegree() > 1]
    if any(n.GetSymbol() == "N" for n in ns) or any(n.GetSymbol() == "F" for n in ns):
        return "SB"
    if any(n.GetSymbol() == "C" and "F" in [m.GetSymbol() for m in n.GetNeighbors()] for n in ns):
        return "SB"
    if any(n.GetSymbol() == "C" and n.GetFormalCharge() == -1 for n in ns):
        return None  # methide sulfonyl: not in il.ff
    return "SO"


def has(terms, t):
    return t in terms or t[::-1] in terms


def check(smiles, terms):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    types = [base_type(a) for a in m.GetAtoms()]
    untyped = sorted({f"{a.GetSymbol()}{a.GetIdx()}" for a, t in zip(m.GetAtoms(), types) if t is None})
    missing = {"bond": set(), "angle": set(), "torsion": set()}
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        t = (types[i], types[j])
        if None not in t and not has(terms["BONDS"], t):
            missing["bond"].add("-".join(min(t, t[::-1])))
    for a in m.GetAtoms():
        for x, y in combinations([n.GetIdx() for n in a.GetNeighbors()], 2):
            t = (types[x], types[a.GetIdx()], types[y])
            if None not in t and not has(terms["ANGLES"], t):
                missing["angle"].add("-".join(min(t, t[::-1])))
    for b in m.GetBonds():
        j, k = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        for i in [n.GetIdx() for n in m.GetAtomWithIdx(j).GetNeighbors() if n.GetIdx() != k]:
            for l in [n.GetIdx() for n in m.GetAtomWithIdx(k).GetNeighbors() if n.GetIdx() not in (j, i)]:
                t = (types[i], types[j], types[k], types[l])
                if None not in t and not has(terms["DIHEDRALS"], t):
                    missing["torsion"].add("-".join(min(t, t[::-1])))
    return untyped, {k: sorted(v) for k, v in missing.items()}


def main(ff):
    _, terms = read_ff(ff)
    ions = pd.read_csv(IONS)
    d = pd.read_csv(DATA, usecols=["IL", "cation", "anion"])
    n_il = pd.concat([d.groupby("cation").IL.nunique(), d.groupby("anion").IL.nunique()])
    n_rows = pd.concat([d.cation.value_counts(), d.anion.value_counts()])
    charges = {ion: k for k, v in CHARGES.items() for ion in v}
    rows = []
    for _, r in ions.iterrows():
        if r.ion in DIRECT:
            untyped, miss = [], {"bond": [], "angle": [], "torsion": []}
        else:
            untyped, miss = check(r.smiles, terms)
        n_miss = sum(len(v) for v in miss.values())
        status = "missing atom types" if untyped else ("missing bonded terms" if n_miss else "all terms in il.ff")
        rows.append(dict(ion=r.ion, kind=r.kind, smiles=r.smiles, n_IL=n_il.get(r.ion, 0),
                         n_rows=n_rows.get(r.ion, 0), bonded=status, charges=charges.get(r.ion, "new"),
                         untyped_atoms=" ".join(untyped), missing_bonds=" ".join(miss["bond"]),
                         missing_angles=" ".join(miss["angle"]), missing_torsions=" ".join(miss["torsion"]),
                         note=DIRECT.get(r.ion, "")))
    t = pd.DataFrame(rows).sort_values(["bonded", "kind", "n_rows"], ascending=[True, True, False])
    t.to_csv(OUT, index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 70, "display.max_rows", 100):
        print(t[["ion", "kind", "n_IL", "n_rows", "bonded", "charges", "untyped_atoms", "missing_bonds",
                 "missing_angles", "missing_torsions"]].to_string(index=False))
    # which ILs could be simulated with what exists, and how much of the data they carry
    ok = set(t.ion[(t.bonded == "all terms in il.ff") & t.charges.str.startswith("published")])
    near = set(t.ion[t.bonded != "missing atom types"])
    il = d.drop_duplicates("IL")
    rows_il = d.IL.value_counts()
    for label, s in (("published charges, all terms", ok), ("no missing atom types", near)):
        sel = il[il.cation.isin(s) & il.anion.isin(s)].IL
        print(f"{label}: {len(sel)} of {il.IL.nunique()} ILs, {rows_il[sel].sum()} of {len(d)} rows")
    print(f"-> {OUT}")


if __name__ == "__main__":
    main(sys.argv[1])
