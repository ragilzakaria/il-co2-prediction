"""Roadmap step 5.2: write the inputs for the modern baselines (Chemprop, TabPFN, MLIP embeddings) into
baselines/inputs/, so the GPU runs see exactly the rows, folds and feature sets of our own models.

baselines/inputs/data.csv       one row per data point, in the row order of prepare() (the order every
                                paper/data table uses): row, IL, cation, anion, SMILES of both ions, T, P,
                                y = x(CO2), and every column of the feature sets below
baselines/inputs/feature_sets.json  column lists: counts, wb97xd3, wb97xd3_sigma (the Phase 5 set)
baselines/inputs/ions.csv       the 62 ions: SMILES, charge, geometry file
baselines/inputs/ions/*.xyz     r2SCAN-3c geometries of the ions (the ones our descriptors come from)

The fold is the anion (leave-one-anion-out, 23 folds). Checks: every ion parses, its SMILES charge is
the charge of the geometry, and the element counts of the SMILES and the geometry agree.

Run from the repository root:
    python scripts/export_baseline_inputs.py
"""
import json
import os
import shutil
import sys
from collections import Counter

import pandas as pd
from rdkit import Chem

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_sigma_moments_feature import prepare, sig_cols  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEST = os.path.join(ROOT, "baselines", "inputs")
SMILES = os.path.join(ROOT, "data", "ions", "ions_with_smiles.csv")
GEOM = os.path.join(ROOT, "calculations", "conformers_crest")


def main():
    df, y, base, _ = prepare()
    sets = {"counts": base["counts"], "wb97xd3": base["wb97xd3"], "wb97xd3_sigma": base["wb97xd3"] + sig_cols()}
    smi = pd.read_csv(SMILES).set_index("ion_abbreviation").smiles
    man = pd.read_csv(os.path.join(GEOM, "manifest.csv")).set_index("ion_abbreviation")

    os.makedirs(os.path.join(DEST, "ions"), exist_ok=True)
    ions = []
    for side in ("cation", "anion"):
        for ion in sorted(df[side].unique()):
            mol = Chem.AddHs(Chem.MolFromSmiles(smi[ion]))
            q = Chem.GetFormalCharge(mol)
            assert q == (1 if side == "cation" else -1), (ion, q)
            name = man.file[ion]
            src = os.path.join(GEOM, "inputs", f"{name}.xyz")
            lines = open(src).read().splitlines()
            elems = Counter(line.split()[0] for line in lines[2:2 + int(lines[0])])
            assert elems == Counter(a.GetSymbol() for a in mol.GetAtoms()), (ion, elems)
            assert f"charge {q:+d}" in lines[1], (ion, lines[1])
            shutil.copy(src, os.path.join(DEST, "ions", f"{name}.xyz"))
            ions.append(dict(ion=ion, kind=side, smiles=smi[ion], charge=q, n_atoms=int(lines[0]),
                             xyz=f"ions/{name}.xyz"))
    pd.DataFrame(ions).to_csv(os.path.join(DEST, "ions.csv"), index=False)

    cols = list(dict.fromkeys(c for s in sets.values() for c in s))
    out = pd.DataFrame({"row": range(len(df)), "IL": df.IL.to_numpy(), "cation": df.cation.to_numpy(),
                        "anion": df.anion.to_numpy(), "cation_smiles": df.cation.map(smi).to_numpy(),
                        "anion_smiles": df.anion.map(smi).to_numpy(), "y": y})
    out = pd.concat([out, df[cols].reset_index(drop=True)], axis=1)
    out.to_csv(os.path.join(DEST, "data.csv"), index=False, float_format="%.10g")
    with open(os.path.join(DEST, "feature_sets.json"), "w") as f:
        json.dump(sets, f, indent=1)
    print(f"{len(out)} rows, {out.IL.nunique()} ILs, {out.anion.nunique()} anions, {len(ions)} ions -> {DEST}")
    print({k: len(v) for k, v in sets.items()})


if __name__ == "__main__":
    main()
