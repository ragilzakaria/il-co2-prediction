"""Roadmap step 5.2: write the inputs for the modern baselines (Chemprop, TabPFN, MLIP embeddings) into
baselines/inputs/, so the GPU runs see exactly the rows, folds and feature sets of our own models.

baselines/inputs/data.csv       one row per data point, in the row order of prepare() (the order every
                                paper/data table uses): row, IL, cation, anion, SMILES of both ions, T, P,
                                y = x(CO2), and every column of the feature sets below
baselines/inputs/feature_sets.json  column lists: counts, wb97xd3, wb97xd3_sigma, and phase5 (wB97X-D3 + ln K_H
                                + σ-moments, check_sigma_moments_feature.phase5_cols; chosen 2 Dec 2026)
baselines/inputs/ions.csv       the 62 ions: SMILES, charge, geometry file, which step-3.2 candidate
baselines/inputs/ions/*.xyz     r2SCAN-3c geometries of the ions, the structure chosen in the COSMO conductor
                                (calculations/conformers_r2scan3c/selected_cosmo.tsv), the one every QM
                                feature comes from

The fold is the anion (leave-one-anion-out, 23 folds). Checks: every ion parses, its SMILES charge is
the charge of the geometry, and the element counts of the SMILES and the geometry agree.

Run from the repository root:
    python scripts/export_baseline_inputs.py
"""
import json
import os
import sys
from collections import Counter

import pandas as pd
from rdkit import Chem

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_sigma_moments_feature import phase5_cols, prepare, sig_cols  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEST = os.path.join(ROOT, "baselines", "inputs")
SMILES = os.path.join(ROOT, "data", "ions", "ions_with_smiles.csv")
GEOM = os.path.join(ROOT, "calculations", "conformers_crest")  # manifest: ion name -> file name, charge
REOPT = os.path.join(ROOT, "calculations", "conformers_r2scan3c")


def write_ions(df, dest):
    """Write the r2SCAN-3c geometry of every ion in df to dest/ions/<file>.xyz, after checking SMILES charge and
    element counts against the geometry; return the ion table (also used by scripts/make_benchmark.py)."""
    chosen = pd.read_csv(os.path.join(REOPT, "selected_cosmo.tsv"), sep="\t").set_index("ion")
    smi = pd.read_csv(SMILES).set_index("ion_abbreviation").smiles
    man = pd.read_csv(os.path.join(GEOM, "manifest.csv")).set_index("ion_abbreviation")

    os.makedirs(os.path.join(dest, "ions"), exist_ok=True)
    ions = []
    for side in ("cation", "anion"):
        for ion in sorted(df[side].unique()):
            mol = Chem.AddHs(Chem.MolFromSmiles(smi[ion]))
            q = Chem.GetFormalCharge(mol)
            assert q == (1 if side == "cation" else -1), (ion, q)
            name = man.file[ion]
            assert int(man.charge[ion]) == q, (ion, man.charge[ion], q)
            c = chosen.loc[name]
            lines = open(os.path.join(REOPT, c.xyz)).read().splitlines()
            n = int(lines[0])
            elems = Counter(line.split()[0] for line in lines[2:2 + n])
            assert elems == Counter(a.GetSymbol() for a in mol.GetAtoms()), (ion, elems)
            with open(os.path.join(dest, "ions", f"{name}.xyz"), "w") as f:
                f.write("\n".join([lines[0], f"{ion} charge {q:+d}; r2SCAN-3c, step-3.2 candidate {c.candidate}, "
                                   f"lowest in the COSMO conductor"] + lines[2:2 + n]) + "\n")
            ions.append(dict(ion=ion, kind=side, smiles=smi[ion], charge=q, n_atoms=n, xyz=f"ions/{name}.xyz",
                             candidate=c.candidate))
    return pd.DataFrame(ions)


def main():
    df, y, base, _ = prepare()
    sets = {"counts": base["counts"], "wb97xd3": base["wb97xd3"], "wb97xd3_sigma": base["wb97xd3"] + sig_cols(),
            "phase5": phase5_cols(base)}
    smi = pd.read_csv(SMILES).set_index("ion_abbreviation").smiles
    ions = write_ions(df, DEST)
    ions.to_csv(os.path.join(DEST, "ions.csv"), index=False)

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
