"""Roadmap step 4.4: systems table and CL&P input files for the short MD runs of every dataset liquid whose ions CL&P
covers (105 of the 110 ILs, 98 % of the data rows): the 81 whose ions il.ff covers with published charges and all
bonded terms (clp_coverage.csv), and 24 more whose ions are built from published CL&P and OPLS-AA fragments with the
terms il.ff lacks added in calculations/md_features/clp_ext.ff (EXTENDED; see README.md there).

For each ion this script either
  - points to CL&P's own file (DIRECT: the ions the CL&P repository has, e.g. c4c1im.zmat for [BMIM]), after
    checking that the file's elemental formula is the ion's; or
  - writes calculations/md_features/ions/<ion>.xyz for fftool: a 3D structure (RDKit ETKDG + MMFF) whose atom names
    are CL&P atom types, assigned by the family rules in type_ion() (alkyl-chain lengths and substitution patterns
    that CL&P has for a sibling ion: [C7MIM] from c6c1im/c8c1im, [N4,1,1,1] from N1111/N4444, ...) or, for the
    EXTENDED ions, in type_extended() (these name ions/il_ext.ff = il.ff + clp_ext.ff, or des.ff for [thma]).
The family rules are checked first: typing the SMILES of every CL&P ion of those families must give exactly the
atom-type counts of CL&P's own file (P4444 uses CT2 for the third chain carbon where P66614 uses CS; both are
q = -0.12 e on the same CT Lennard-Jones type, so CT2 is read as CS). Every generated ion must have a total charge
of +-1 e from the charges of the force-field file it names.

Box size: about 15,000 atoms (the size of the step 4.1 boxes the short protocol was checked on), i.e.
n_pairs = round(15000 / atoms per ion pair). The starting density (Packmol packs at 80 % of it, build.py) is an
estimate from the ions' van der Waals volumes (RDKit), V_m = (V_cation + V_anion) N_A / k, with the packing factor k
fitted to the experimental densities of [BMIM][BF4], [BMIM][PF6] and [BMIM][Tf2N]; the NPT stages relax it.

Writes calculations/md_features/systems.tsv (rows in order of data rows, most first), ions/*.xyz and ions/il_ext.ff.
Run from the repository root (needs RDKit):
    python scripts/make_md44_systems.py <CL&P folder: github.com/paduagroup/clandp> [--ff clp08|clp10]
"""
import argparse
import collections
import os
import re
import sys

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "calculations", "md_features")
COVERAGE = os.path.join(ROOT, "calculations", "md_forcefield", "clp_coverage.csv")
EXTRA = os.path.join(OUT, "clp_ext.ff")  # terms il.ff lacks, for the EXTENDED ions
IONS = os.path.join(ROOT, "baselines", "inputs", "ions.csv")
DATA = os.path.join(ROOT, "baselines", "inputs", "data.csv")
TARGET_ATOMS = 15000
NA = 6.02214076e23

# CL&P's own files for our ions
DIRECT = {
    "[BMIM]": "c4c1im.zmat", "[EMIM]": "c2c1im.zmat", "[HMIM]": "c6c1im.zmat", "[OMIM]": "c8c1im.zmat",
    "[MMIM]": "c1c1im.zmat", "[PMIM]": "c3c1im.zmat", "[BBIM]": "c4c4im.zmat", "[BMMIM]": "c4c1c1im.zmat",
    "[C8F13MIM]": "c8fc1im.zmat", "[C3MPYR]": "c3c1pyrr.zmat", "[BMPYR]": "c4c1pyrr.zmat", "[C4PY]": "c4pyri.zmat",
    "[N1,1,1,2-OH]": "cholinium.xyz",
    "[Tf2N]": "ntf2.zmat", "[BF4]": "BF4.zmat", "[PF6]": "PF6.zmat", "[C(CN)3]": "CCN3.xyz", "[TfO]": "otf.zmat",
    "[DCA]": "dca.zmat", "[SCN]": "SCN.zmat", "[MeSO4]": "c1SO4.zmat", "[BETA]": "beti.zmat", "[EtSO4]": "c2SO4.zmat",
    "[MeSO3]": "c1SO3.zmat", "[TFA]": "tfa.zmat", "[FSA]": "fsi.zmat", "[TOS]": "tso.zmat",
}

# CL&P ions of the families type_ion() handles, to check the rules against: file -> SMILES
CHECK = {
    "c1c1im.zmat": "CN1C=C[N+](=C1)C", "c2c1im.zmat": "CCN1C=C[N+](=C1)C", "c3c1im.zmat": "CCCN1C=C[N+](=C1)C",
    "c4c1im.zmat": "CCCCN1C=C[N+](=C1)C", "c6c1im.zmat": "CCCCCCN1C=C[N+](=C1)C",
    "c8c1im.zmat": "CCCCCCCCN1C=C[N+](=C1)C", "c12c1im.zmat": "CCCCCCCCCCCCN1C=C[N+](=C1)C",
    "c4c4im.zmat": "CCCCN1C=C[N+](=C1)CCCC", "c4c1c1im.zmat": "CCCCN1C=C[N+](=C1C)C",
    "c1c1pyrr.zmat": "C[N+]1(C)CCCC1", "c3c1pyrr.zmat": "CCC[N+]1(C)CCCC1", "c4c1pyrr.zmat": "CCCC[N+]1(C)CCCC1",
    "c2o1mpyr.xyz": "COCC[N+]1(C)CCCC1",
    "N1111.zmat": "C[N+](C)(C)C", "N2222.xyz": "CC[N+](CC)(CC)CC", "N4444.xyz": "CCCC[N+](CCCC)(CCCC)CCCC",
    "P1111.zmat": "C[P+](C)(C)C", "P4444.xyz": "CCCC[P+](CCCC)(CCCC)CCCC",
    "P66614.zmat": "CCCCCCCCCCCCCC[P+](CCCCCC)(CCCCCC)CCCCCC", "P111i4.xyz": "C[P+](C)(C)CC(C)C",
}
SAME = {"CT2": "CS"}  # identical CL&P parameters (see above)

H_OF = {"C1": "H1", "C1A": "H1", "C1P": "H1", "CPI4": "H1", "CCR": "H1", "CI4": "HI4", "C3O": "HY",
        "CR": "HCR", "CRM": None, "CW": "HCW"}  # every other carbon carries HC


def read_ff(path):
    """CL&P ATOMS section: type -> (mass, charge)."""
    out, on = {}, False
    for line in open(path):
        s = line.split()
        if line.startswith("ATOMS"):
            on = True
        elif line.startswith(("BONDS", "BONDED")):
            on = False
        elif on and s and not s[0].startswith("#"):
            out[s[0]] = (float(s[2]), float(s[3]))
    return out


def file_types(path):
    """Atom types (in order) and force-field file named in a CL&P .zmat or .xyz file."""
    lines = open(path).read().splitlines()
    if path.endswith(".xyz"):
        n = int(lines[0])
        return [l.split()[0] for l in lines[2:2 + n]], lines[1].split()[-1]
    lines = [l for l in lines if not l.lstrip().startswith("#")]
    k = next(i for i, l in enumerate(lines) if l.strip()) + 1  # line after the molecule name
    while not lines[k].strip():
        k += 1
    types = []
    while k < len(lines) and lines[k].strip():  # z-matrix block: "n TYPE ..." or "TYPE ..."
        t = lines[k].split()
        types.append(t[1] if re.match(r"^\d+$", t[0]) else t[0])
        k += 1
    ffname = [l.strip() for l in lines if l.strip()][-1]
    return types, ffname


ELEMENT_OF_MASS = {1: "H", 10: "B", 11: "B", 12: "C", 14: "N", 15: "O", 16: "O", 18: "F", 19: "F", 30: "P", 31: "P",
                   32: "S"}


def element(mass):
    return ELEMENT_OF_MASS[int(round(mass))]


def formula_smiles(smiles):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    return collections.Counter(a.GetSymbol() for a in m.GetAtoms())


def chain_types(m, t, head, root, head_kind):
    """Type a substituent of `head` (an N or P) starting at carbon `root`: walk outwards and apply the CL&P rules."""
    depth, prev, frontier = {root: 1}, {root: head}, [root]
    while frontier:
        nxt = []
        for i in frontier:
            for nb in m.GetAtomWithIdx(i).GetNeighbors():
                j = nb.GetIdx()
                if nb.GetAtomicNum() > 1 and j != prev[i] and j not in depth and t[j] is None:
                    depth[j], prev[j] = depth[i] + 1, i
                    nxt.append(j)
        frontier = nxt
    for i, d in depth.items():
        a = m.GetAtomWithIdx(i)
        z, nh = a.GetAtomicNum(), a.GetTotalNumHs(includeNeighbors=True)
        heavy = [nb for nb in a.GetNeighbors() if nb.GetAtomicNum() > 1]
        on_o = any(nb.GetAtomicNum() == 8 for nb in heavy)
        if z == 8:
            t[i] = "OY" if len(heavy) == 2 else None  # ether oxygen; anything else is left untyped (error)
        elif z != 6:
            t[i] = None
        elif d == 1 and head_kind == "P":
            isobutyl = any(nb.GetIdx() != head and nb.GetTotalNumHs(includeNeighbors=True) == 1 and
                           sum(x.GetAtomicNum() == 6 for x in nb.GetNeighbors()) == 3 for nb in heavy)
            t[i] = "CPI4" if isobutyl else "C1P"
        elif d == 1:
            t[i] = "C1" if nh == 3 else "C1A"
        elif d == 2 and on_o:
            t[i] = "COM"
        elif d == 2 and head_kind == "P" and nh == 1 and len(heavy) == 3:
            t[i] = "CI4"
        elif d == 2 and nh == 3:
            t[i] = "CE"
        elif d == 2:
            t[i] = "C2"
        elif on_o and nh == 3:
            t[i] = "C3O"
        else:
            t[i] = "CT" if nh == 3 else "CS"


def type_ion(smiles):
    """CL&P atom types (heavy atoms and hydrogens, RDKit atom order with explicit H) for the cation families
    alkylimidazolium (incl. C2-methyl), alkylpyrrolidinium, tetraalkylammonium (incl. methoxyethyl),
    tetraalkylphosphonium (incl. isobutyl), and for nitrate; None if the ion is outside these."""
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    t = [None] * m.GetNumAtoms()
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    ri = m.GetRingInfo()
    heads = []  # (head atom, kind) whose non-ring carbon substituents are chains
    if sorted(s for s in sym if s != "H") == ["N", "O", "O", "O"]:  # nitrate
        return m, ["NO" if s == "N" else "ON" for s in sym]
    ring5 = [r for r in ri.AtomRings() if len(r) == 5]
    imid = [r for r in ring5 if sum(sym[i] == "N" for i in r) == 2 and all(m.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    if imid:
        r = imid[0]
        ns = [i for i in r if sym[i] == "N"]
        c2 = [i for i in r if sym[i] == "C" and all(nb.GetIdx() in ns for nb in m.GetAtomWithIdx(i).GetNeighbors()
                                                     if nb.GetIdx() in r)][0]
        c2_me = [nb.GetIdx() for nb in m.GetAtomWithIdx(c2).GetNeighbors() if nb.GetAtomicNum() == 6 and nb.GetIdx() not in r]
        for i in r:
            t[i] = "CW" if sym[i] == "C" else ("NAM" if c2_me else "NA")
        t[c2] = "CRM" if c2_me else "CR"
        for i in c2_me:
            t[i] = "CCR"
        heads = [(i, "N") for i in ns]
    elif any(sym[i] == "N" and m.GetAtomWithIdx(i).GetFormalCharge() == 1 and
             not m.GetAtomWithIdx(i).GetIsAromatic() for r in ring5 for i in r):  # pyrrolidinium
        r = [r for r in ring5 if any(sym[i] == "N" for i in r)][0]
        n = [i for i in r if sym[i] == "N"][0]
        t[n] = "N4"
        for i in r:
            if i != n:
                t[i] = "C1A" if m.GetBondBetweenAtoms(i, n) else "C2"
        heads = [(n, "N")]
    else:
        for a in m.GetAtoms():
            if a.GetFormalCharge() == 1 and a.GetSymbol() in ("N", "P") and a.GetDegree() == 4 and not a.IsInRing():
                t[a.GetIdx()] = "N4" if a.GetSymbol() == "N" else "P3"
                heads = [(a.GetIdx(), a.GetSymbol())]
    if not heads:
        return m, None
    for h, kind in heads:
        for nb in m.GetAtomWithIdx(h).GetNeighbors():
            if nb.GetAtomicNum() == 6 and t[nb.GetIdx()] is None:
                chain_types(m, t, h, nb.GetIdx(), kind)
    for a in m.GetAtoms():  # hydrogens follow the carbon they sit on
        if a.GetAtomicNum() == 1:
            c = a.GetNeighbors()[0].GetIdx()
            t[a.GetIdx()] = H_OF.get(t[c], "HC") if t[c] else None
    return m, (None if None in t else t)


# Ions that il.ff does not fully cover, built from published CL&P and OPLS-AA fragments with the terms in
# calculations/md_features/clp_ext.ff (see README.md there): typed by type_extended(), written with il_ext.ff
# (il.ff + clp_ext.ff); [thma] needs no new term and uses CL&P's des.ff (cholinium hydroxyethyl types).
EXTENDED = ["[HOC2MIM]", "[HOC3MIM]", "[aMIM]", "[HMPY]", "[PMPY]", "[C4MPY]", "[HOEPY]", "[COCMPYR]", "[PMPip]",
            "[thma]", "[MDEGSO4]", "[NfO]", "[C3F7CO2]", "[DMPO4]", "[DEPO4]"]
EXT_FF = "il_ext.ff"
# the same typing rules, checked against CL&P's own files of each family (atom-type counts)
CHECK_EXT = {"c2OHc1im.zmat": "OCCN1C=[N+](C=C1)C", "c4pyri.zmat": "CCCC[n+]1ccccc1", "c2py.xyz": "CC[n+]1ccccc1",
             "c3c1pyrr.zmat": "CCC[N+]1(C)CCCC1", "c2o1mpyr.xyz": "COCC[N+]1(C)CCCC1",
             "cholinium.xyz": "C[N+](C)(C)CCO", "c2SO4.zmat": "CCOS(=O)(=O)[O-]"}


def _heavy(m, i, skip=()):
    return [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetAtomicNum() > 1 and n.GetIdx() not in skip]


def _walk(m, head, root):
    """Heavy atoms of the unbranched substituent of `head` that starts at `root`, outwards."""
    out, prev, i = [root], head, root
    while True:
        nxt = _heavy(m, i, skip=(prev,))
        if not nxt:
            return out
        assert len(nxt) == 1, "branched substituent"
        prev, i = i, nxt[0]
        out.append(i)


def _n_chain(m, t, head, root, ff):
    """CL&P types of a substituent on a cationic N: the N-CH2 (or N-CH3) group carries +0.09 (+0.22) and the rest
    of the chain +0.13, placed on its second carbon (CL&P's rule for alkyl, ether and hydroxyl chains)."""
    c = _walk(m, head, root)
    s = "".join(m.GetAtomWithIdx(i).GetSymbol() for i in c)
    if s == "C":
        names = ["C1"]
    elif s == "COC":  # methoxymethyl
        names = ["C1AO", "OY", "C3O"]
    elif s == "CCOC":  # methoxyethyl (CL&P c2o1mpyr)
        names = ["C1A", "COM", "OY", "C3O"]
    elif s == "CO":
        raise ValueError("hydroxymethyl")
    elif s.endswith("O"):  # hydroxyalkyl: CL&P c2OHc1im / des.ff cholinium, OPLS-AA alcohol CH2OH
        names = {"CCO": ["C1A", "COL" if ff == "des.ff" else "C2O", "OH"], "CCCO": ["C1A", "C2", "CTO", "OH"]}[s]
    elif m.GetBondBetweenAtoms(c[1], c[2]) if len(c) > 2 else False:
        if m.GetBondBetweenAtoms(c[1], c[2]).GetBondType() == Chem.BondType.DOUBLE:  # allyl
            names = ["C1A", "CMA", "CMB"]
        else:
            names = ["C1A", "C2"] + ["CS"] * (len(c) - 3) + ["CT"]
    else:
        names = ["C1A", "CE"]
    for i, n in zip(c, names):
        t[i] = n
    for i, n in zip(c, names):
        for h in (x for x in m.GetAtomWithIdx(i).GetNeighbors() if x.GetAtomicNum() == 1):
            t[h.GetIdx()] = {"C1": "H1", "C1A": "H1", "C1AO": "H1", "C3O": "HY", "CTO": "HCO", "OH": "HO",
                             "CMA": "HCM", "CMB": "HCM"}.get(n, "HC")


def type_extended(smiles):
    """CL&P types (RDKit atom order, explicit H) and force-field file for the EXTENDED ions."""
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    t = [None] * m.GetNumAtoms()
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    ri = m.GetRingInfo()
    dist = Chem.GetDistanceMatrix(m)
    ff = EXT_FF
    hs = lambda i: [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetAtomicNum() == 1]
    nplus = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "N" and a.GetFormalCharge() == 1]
    if nplus:  # cations
        rings = [r for r in ri.AtomRings() if any(sym[i] == "N" for i in r)]
        heads = []
        if rings and len(rings[0]) == 5 and sum(sym[i] == "N" for i in rings[0]) == 2:  # imidazolium
            r = rings[0]
            ns = [i for i in r if sym[i] == "N"]
            for i in r:
                if sym[i] == "N":
                    t[i] = "NA"
                else:
                    t[i] = "CR" if all(j in ns for j in _heavy(m, i)) else "CW"
                    for h in hs(i):
                        t[h] = "HCR" if t[i] == "CR" else "HCW"
            heads = ns
        elif rings and len(rings[0]) == 6 and m.GetAtomWithIdx(nplus[0]).GetIsAromatic():  # pyridinium
            r, n = rings[0], nplus[0]
            t[n] = "NAP"
            for i in r:
                if i == n:
                    continue
                t[i] = {1: "CAPO", 2: "CAPM", 3: "CAPP"}[int(dist[n][i])]
                for h in hs(i):
                    t[h] = "HAP"
                for j in _heavy(m, i, skip=r):  # ring methyl: OPLS-AA CT/HC, ipso carbon CAPM + HAP
                    t[i], t[j] = "CAPX", "CT"
                    for h in hs(j):
                        t[h] = "HC"
            heads = [n]
        elif rings:  # pyrrolidinium, piperidinium
            r, n = rings[0], nplus[0]
            t[n] = "N4"
            for i in r:
                if i != n:
                    t[i] = {1: "C1A", 2: "C2", 3: "CS"}[int(dist[n][i])]
                    for h in hs(i):
                        t[h] = "H1" if t[i] == "C1A" else "HC"
            heads = [n]
        else:  # acyclic ammonium with hydroxyethyl chains: CL&P des.ff (cholinium)
            t[nplus[0]] = "N4"
            heads, ff = [nplus[0]], "des.ff"
        for h in heads:
            for j in _heavy(m, h):
                if t[j] is None:
                    _n_chain(m, t, h, j, ff)
    elif "S" in sym and "F" not in sym:  # alkyl sulfate, chain with ether oxygens
        for a in m.GetAtoms():
            i, z = a.GetIdx(), a.GetSymbol()
            hv = _heavy(m, i)
            if z == "S":
                t[i] = "SO"
            elif z == "O":
                t[i] = "OS4" if len(hv) == 1 else ("OC4" if "S" in [sym[j] for j in hv] else "OY")
            elif z == "C":
                on_oc = any(sym[j] == "O" and "S" in [sym[k] for k in _heavy(m, j)] for j in hv)
                on_oy = any(sym[j] == "O" and len(_heavy(m, j)) == 2 and "S" not in [sym[k] for k in _heavy(m, j)]
                            for j in hv)
                if on_oc:
                    t[i], th = "CS4", "HS4"
                elif on_oy:
                    t[i], th = ("C3O" if len(hs(i)) == 3 else "CSO"), "HY"
                else:
                    t[i], th = ("CT" if len(hs(i)) == 3 else "CS"), "HC"
                for h in hs(i):
                    t[h] = th
    elif "S" in sym:  # perfluoroalkanesulfonate (triflate charges on SO3, longer-chain CL&P types on the chain)
        s = sym.index("S")
        for a in m.GetAtoms():
            i, z = a.GetIdx(), a.GetSymbol()
            if z == "S":
                t[i] = "SBT"
            elif z == "O":
                t[i] = "OTF"
            elif z == "C":
                nf = sum(sym[j] == "F" for j in _heavy(m, i))
                t[i] = "C1F" if dist[s][i] == 1 else ("CEF" if nf == 3 else "CSF")
                for j in _heavy(m, i):
                    if sym[j] == "F":
                        t[j] = "F1" if dist[s][i] == 1 else "F"
    elif "P" in sym:  # dialkyl phosphate, OPLS-AA
        for a in m.GetAtoms():
            i, z = a.GetIdx(), a.GetSymbol()
            if z == "P":
                t[i] = "PDP"
            elif z == "O":
                t[i] = "ODP" if len(_heavy(m, i)) == 1 else "OSP"
            elif z == "C":
                if any(sym[j] == "O" for j in _heavy(m, i)):
                    t[i], th = ("CDP" if len(hs(i)) == 3 else "CEP"), "HDP"
                else:
                    t[i], th = "CT", "HC"
                for h in hs(i):
                    t[h] = th
    else:  # perfluoroalkyl carboxylate
        co = next(a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "C" and
                  sum(sym[j] == "O" for j in _heavy(m, a.GetIdx())) == 2)
        for a in m.GetAtoms():
            i, z = a.GetIdx(), a.GetSymbol()
            if z == "O":
                t[i] = "O2F"
            elif i == co:
                t[i] = "CO2"
            elif z == "C":
                nf = sum(sym[j] == "F" for j in _heavy(m, i))
                t[i] = "CFA2" if dist[co][i] == 1 else ("CTF" if nf == 3 else "CSF")
                for j in _heavy(m, i):
                    if sym[j] == "F":
                        t[j] = "FFA" if t[i] == "CFA2" else "F"
    return m, (None if None in t else t), ff


def write_xyz(m, types, name, path, ff="il.ff", seed=0xC1A9):
    mh = Chem.Mol(m)
    assert AllChem.EmbedMolecule(mh, randomSeed=seed) == 0, name
    AllChem.MMFFOptimizeMolecule(mh, maxIters=2000)
    xyz = mh.GetConformer().GetPositions()
    with open(path, "w") as f:
        f.write(f"{len(types)}\n{name} {ff}\n")
        for ty, (x, y, z) in zip(types, xyz):
            f.write(f"{ty:<5s} {x:12.5f} {y:12.5f} {z:12.5f}\n")
    return mh


def vdw_volume(smiles, seed=7):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=seed)
    AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
    return AllChem.ComputeMolVolume(m, gridSpacing=0.2)  # A^3


def slug(ion):
    return re.sub(r"[^a-z0-9]", "", ion.lower())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("clandp")
    ap.add_argument("--ff", default="clp08", choices=["clp08", "clp10"])
    a = ap.parse_args()
    ff = read_ff(os.path.join(a.clandp, "il.ff"))
    ff.update({k: v for k, v in read_ff(os.path.join(a.clandp, "des.ff")).items() if k not in ff})
    ok_all = True

    # 1. the family rules reproduce CL&P's own files
    print("Typing rules against CL&P's own files (atom-type counts):")
    for fn, smi in CHECK.items():
        want = collections.Counter(SAME.get(x, x) for x in file_types(os.path.join(a.clandp, fn))[0])
        _, got = type_ion(smi)
        got = collections.Counter(got or [])
        same = got == want
        ok_all &= same
        print(f"  {fn:15s} {'same' if same else 'DIFFERENT'}" + ("" if same else f"  file {dict(want)}  rules {dict(got)}"))

    for fn, smi in CHECK_EXT.items():
        want = collections.Counter(SAME.get(x, x) for x in file_types(os.path.join(a.clandp, fn))[0])
        got = collections.Counter(type_extended(smi)[1] or [])
        same = got == want
        ok_all &= same
        print(f"  {fn:15s} {'same' if same else 'DIFFERENT'} (extended rules)" +
              ("" if same else f"  file {dict(want)}  rules {dict(got)}"))

    # 2. every ready ion: CL&P file (formula checked) or generated file (charge checked)
    ffs = {"il.ff": ff, "des.ff": read_ff(os.path.join(a.clandp, "des.ff")),
           EXT_FF: {**read_ff(os.path.join(a.clandp, "il.ff")), **read_ff(EXTRA)}}
    cov = pd.read_csv(COVERAGE)
    ready = set(cov.ion[(cov.bonded == "all terms in il.ff") & cov.charges.str.startswith("published")])
    ready |= set(EXTENDED)
    ions = pd.read_csv(IONS).set_index("ion")
    d = pd.read_csv(DATA, usecols=["IL", "cation", "anion"])
    il = d.groupby(["IL", "cation", "anion"]).size().rename("n_rows").reset_index()
    il = il[il.cation.isin(ready) & il.anion.isin(ready)].sort_values("n_rows", ascending=False)
    used = set(il.cation) | set(il.anion)  # ready ions whose counter-ion is ready too
    os.makedirs(os.path.join(OUT, "ions"), exist_ok=True)
    for f in os.listdir(os.path.join(OUT, "ions")):
        os.remove(os.path.join(OUT, "ions", f))
    with open(os.path.join(OUT, "ions", EXT_FF), "w") as f:  # il.ff followed by our additions
        f.write(f"# {EXT_FF}: CL&P il.ff (github.com/paduagroup/clandp, MIT licence) followed by ../clp_ext.ff;\n"
                f"# written by scripts/make_md44_systems.py, do not edit\n")
        f.write(open(os.path.join(a.clandp, "il.ff")).read())
        f.write("\n" + open(EXTRA).read())
    info = {}
    print(f"\nIons ({len(used)} in liquids that CL&P covers, {len(set(EXTENDED) & used)} with clp_ext.ff or des.ff):")
    for ion in sorted(used):
        smi, kind = ions.loc[ion, "smiles"], ions.loc[ion, "kind"]
        want_q = 1.0 if kind == "cation" else -1.0
        if ion in EXTENDED:
            m, types, fffile = type_extended(smi)
            if types is None:
                print(f"  {ion:14s} NOT TYPED")
                ok_all = False
                continue
            fx = ffs[fffile]
            q = sum(fx[x][1] for x in types)
            elem_ok = all(element(fx[x][0]) == at.GetSymbol() for x, at in zip(types, m.GetAtoms()))
            good = elem_ok and abs(q - want_q) < 1e-6
            fn = f"{slug(ion)}.xyz"
            write_xyz(m, types, slug(ion), os.path.join(OUT, "ions", fn), ff=fffile)
            src = f"generated ions/{fn} ({fffile})"
        elif ion in DIRECT:
            fn = DIRECT[ion]
            types, ffname = file_types(os.path.join(a.clandp, fn))
            form = collections.Counter(element(ff[x][0]) for x in types)
            q = sum(ff[x][1] for x in types)
            good = form == formula_smiles(smi) and abs(q - want_q) < 1e-6
            src = f"CL&P {fn} ({ffname})"
        else:
            m, types = type_ion(smi)
            if types is None:
                print(f"  {ion:14s} NOT TYPED")
                ok_all = False
                continue
            q = sum(ff[x][1] for x in types)
            elem_ok = all(element(ff[x][0]) == at.GetSymbol() for x, at in zip(types, m.GetAtoms()))
            good = elem_ok and abs(q - want_q) < 1e-6
            fn = f"{slug(ion)}.xyz"
            write_xyz(m, types, slug(ion), os.path.join(OUT, "ions", fn))
            src = f"generated ions/{fn}"
        ok_all &= good
        info[ion] = dict(file=fn, n_atoms=len(types), M=Descriptors.MolWt(Chem.MolFromSmiles(smi)),
                         V=vdw_volume(smi))
        print(f"  {ion:14s} {len(types):3d} atoms  q {q:+.3f}  {'ok' if good else 'CHECK FAILED'}  {src}")

    # 3. density estimate: packing factor from the three [BMIM] liquids of step 4.1
    known = {("[BMIM]", "[BF4]"): 1.209, ("[BMIM]", "[PF6]"): 1.363, ("[BMIM]", "[Tf2N]"): 1.436}
    k = np.mean([(info[c]["V"] + info[an]["V"]) * 1e-24 * NA * rho / (info[c]["M"] + info[an]["M"])
                 for (c, an), rho in known.items()])
    print(f"\npacking factor k = {k:.3f}:", ", ".join(
        f"{c}{an} {(info[c]['M'] + info[an]['M']) * k / ((info[c]['V'] + info[an]['V']) * 1e-24 * NA):.3f} "
        f"(exp {rho})" for (c, an), rho in known.items()))

    # 4. systems table
    rows = []
    for _, r in il.iterrows():
        c, an = info[r.cation], info[r.anion]
        n_pair = c["n_atoms"] + an["n_atoms"]
        M = c["M"] + an["M"]
        rows.append(dict(name=f"{slug(r.cation)}_{slug(r.anion)}", ff=a.ff,
                         cation=c["file"], anion=an["file"], n_pairs=int(round(TARGET_ATOMS / n_pair)),
                         M_gmol=round(M, 2), rho_est_gcm3=round(M * k / ((c["V"] + an["V"]) * 1e-24 * NA), 3),
                         T_K=298.15, IL=r.IL, cation_ion=r.cation, anion_ion=r.anion, atoms_per_pair=n_pair,
                         n_rows=r.n_rows))
    t = pd.DataFrame(rows)
    assert t.name.is_unique
    t.to_csv(os.path.join(OUT, "systems.tsv"), sep="\t", index=False)
    print(f"\n{len(t)} liquids, {t.n_rows.sum()} of {len(d)} data rows; ion pairs {t.n_pairs.min()}-{t.n_pairs.max()}, "
          f"atoms {int((t.n_pairs * t.atoms_per_pair).min())}-{int((t.n_pairs * t.atoms_per_pair).max())} (+ 10 CO2)"
          f" -> {os.path.join(OUT, 'systems.tsv')}")
    if not ok_all:
        sys.exit("some checks failed (see above)")


if __name__ == "__main__":
    main()
