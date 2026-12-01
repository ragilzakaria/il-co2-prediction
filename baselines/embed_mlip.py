"""Step 5.2 baseline, part 1: per-ion embeddings from a pretrained machine-learned interatomic potential.

Each of the 62 ions (inputs/ions.csv, r2SCAN-3c geometries) goes through the MLIP once; the invariant
per-atom descriptors of every interaction layer are pooled over the atoms (mean, and sum, which keeps the
size of the ion). Part 2 (run_embedding_gb.py) uses them as features in the same leave-one-anion-out
gradient boosting as our physics features.

Models (--model):
  mace-off-small / -medium / -large   MACE-OFF23 (Kovacs et al. 2025, JACS): organic molecules, SPICE data.
                                      Trained on neutral molecules and has no charge input, so for ions
                                      the embeddings are out of domain (part of what the baseline tests).
  mace-omol                           MACE-OMOL-0 (trained on Meta's OMol25, which contains ions); total
                                      charge and spin are passed in (atoms.info["charge"], ["spin"]).

Ions with an element the model was not trained on get no embedding (NaN; gradient boosting handles missing
values): for MACE-OFF23 (H, C, N, O, F, P, S, Cl, Br, I) these are the boron anions [BF4] and [TCB].
The model files are downloaded by mace-torch on first use. A GPU helps but is not needed (62 ions of up
to 101 atoms: seconds to minutes on a CPU).

Output: results/emb_<model>.csv: ion, then <pool>_<k> columns (mean_0 ... and sum_0 ...), and the energy.

Run:
    python embed_mlip.py --model mace-off-medium
    python embed_mlip.py --model mace-omol
"""
import argparse
import os

import numpy as np
import pandas as pd

from common import INPUTS, RESULTS


def calculator(model, device):
    if model.startswith("mace-off-"):
        from mace.calculators import mace_off
        return mace_off(model=model.split("-")[-1], device=device, default_dtype="float64")
    if model == "mace-omol":
        from mace.calculators import mace_omol
        return mace_omol(model="extra_large", device=device, default_dtype="float64")
    raise ValueError(model)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--model", default="mace-off-medium",
                   choices=["mace-off-small", "mace-off-medium", "mace-off-large", "mace-omol"])
    a = p.parse_args()

    import torch
    from ase.io import read
    device = "cuda" if torch.cuda.is_available() else "cpu"
    calc = calculator(a.model, device)
    known = set(int(z) for z in calc.z_table.zs)
    ions = pd.read_csv(os.path.join(INPUTS, "ions.csv"))
    rows, missing = [], []
    for ion in ions.itertuples():
        atoms = read(os.path.join(INPUTS, ion.xyz))
        if not set(atoms.numbers) <= known:  # e.g. boron for MACE-OFF23: no embedding, left empty (NaN)
            missing.append(ion.ion)
            rows.append({"ion": ion.ion})
            print(f"{ion.ion:14s} skipped: elements {sorted(set(atoms.get_chemical_symbols()))} not all in the model",
                  flush=True)
            continue
        atoms.info.update(charge=int(ion.charge), spin=1)
        atoms.calc = calc
        d = np.asarray(calc.get_descriptors(atoms, invariants_only=True, num_layers=-1), float)
        assert d.shape[0] == len(atoms), d.shape
        row = {"ion": ion.ion, "energy_eV": float(atoms.get_potential_energy())}
        row.update({f"mean_{k}": v for k, v in enumerate(d.mean(0))})
        row.update({f"sum_{k}": v for k, v in enumerate(d.sum(0))})
        rows.append(row)
        print(f"{ion.ion:14s} {len(atoms):3d} atoms, descriptor {d.shape[1]}", flush=True)
    os.makedirs(RESULTS, exist_ok=True)
    out = os.path.join(RESULTS, f"emb_{a.model}.csv")
    pd.DataFrame(rows).to_csv(out, index=False, float_format="%.8g")
    print(f"{len(rows) - len(missing)} of {len(rows)} ions embedded -> {out} (device {device})"
          + (f"; no embedding (NaN) for {', '.join(missing)}" if missing else ""))


if __name__ == "__main__":
    main()
