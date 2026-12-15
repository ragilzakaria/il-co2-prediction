"""Shared helpers for the step 5.2 baselines: data, leave-one-anion-out folds, validation split, output.

Self-contained (numpy and pandas only), so this folder can be copied to the GPU machine on its own.
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.join(HERE, "inputs")
RESULTS = os.path.join(HERE, "results")
SEEDS = (42, 1, 2, 3, 4)  # the seeds of our gradient-boosting runs (check_seed_spread.py)


def load():
    df = pd.read_csv(os.path.join(INPUTS, "data.csv"))
    with open(os.path.join(INPUTS, "feature_sets.json")) as f:
        sets = json.load(f)
    assert (df.row.to_numpy() == np.arange(len(df))).all()
    return df, sets


def folds(df, only=None):
    """Leave-one-anion-out: (anion, train index, test index), anions in sorted order."""
    for a in sorted(df.anion.unique()):
        if only and a not in only:
            continue
        te = np.flatnonzero(df.anion.to_numpy() == a)
        tr = np.flatnonzero(df.anion.to_numpy() != a)
        yield a, tr, te


def val_split(df, tr, seed, frac=0.1):
    """Early-stopping split inside the training anions: about 10 % of the training ILs, whole ILs, so the
    stopping point is not tuned on near-duplicates of training rows. Never touches the held-out anion."""
    rng = np.random.default_rng(seed)
    ils = np.array(sorted(df.IL.iloc[tr].unique()))
    val_ils = set(rng.choice(ils, max(1, round(frac * len(ils))), replace=False))
    is_val = df.IL.iloc[tr].isin(val_ils).to_numpy()
    return tr[~is_val], tr[is_val]


def parser(description):
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
    p.add_argument("--only", nargs="+", help="run only these anions (e.g. --only '[BF4]')")
    p.add_argument("--smoke", action="store_true", help="2 anions, tiny settings: check that it runs")
    p.add_argument("--redo", action="store_true", help="rerun seeds whose results file already exists")
    return p


def done(name, seed):
    """True if results/<name>__seed<seed>.csv exists (runs may be cut off; finished seeds are not redone)."""
    return os.path.exists(os.path.join(RESULTS, f"{name}__seed{seed}.csv"))


def save(name, seed, df, oof, extra=None, t0=None):
    """Write out-of-fold predictions: results/<name>__seed<seed>.csv (row, anion, y, pred)."""
    os.makedirs(RESULTS, exist_ok=True)
    done = ~np.isnan(oof)
    out = pd.DataFrame({"row": df.row[done], "anion": df.anion[done], "y": df.y[done], "pred": oof[done]})
    path = os.path.join(RESULTS, f"{name}__seed{seed}.csv")
    out.to_csv(path, index=False, float_format="%.6f")
    mae = np.abs(out.pred - out.y).mean()
    per = (out.pred - out.y).abs().groupby(out.anion).mean()
    took = f", {time.time() - t0:.0f} s" if t0 else ""
    print(f"{name} seed {seed}: pooled MAE {mae:.4f}, mean per-anion {per.mean():.4f} "
          f"({done.sum()} rows, {out.anion.nunique()} anions{took}) -> {path}", flush=True)
    if extra:
        with open(path.replace(".csv", ".json"), "w") as f:
            json.dump(extra, f, indent=1)
    return mae
