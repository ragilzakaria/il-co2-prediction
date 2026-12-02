"""Nested leave-one-anion-out selection of the feature set (roadmap step 5, after the switch to COSMO-phase
structures).

Phase 5 was fixed on wB97X-D3 + σ. With the new structures wB97X-D3 + ln K_H + σ has the lower pooled
leave-one-anion-out MAE (check_seed_spread.py), but choosing it from those numbers would be choosing on the
held-out anions. Here the choice is made inside each outer fold: for held-out anion k, every candidate set
gets an inner leave-one-anion-out over the other 22 anions, the set with the lowest inner pooled MAE is
chosen, and only that set's outer model predicts anion k. The pooled MAE of these predictions is the error
of the whole procedure (selection included), and the per-fold choices show whether the selection is stable.

The model trained without anions j and k is the same in outer fold j (inner hold-out k) and outer fold k
(inner hold-out j), so each pair is fitted once: 253 pair fits + 23 outer fits per set and seed.

Criterion: inner pooled MAE over rows (the quantity reported). Also recorded: the choice by the inner MAE
averaged over anions, which [Tf2N] (4,104 rows) cannot dominate.

Output: paper/data/nested_selection.csv   one row per seed and outer fold: inner MAEs, choices, outer errors
        paper/data/nested_selection_summary.csv

Run from the repository root:
    python scripts/check_nested_selection.py [--seeds 5] [--workers 7] [--all-sets]
    python scripts/check_nested_selection.py --summary   (summary again from nested_selection.csv)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_cosmors_feature import OUT, arg  # noqa: E402
from check_seed_spread import feature_sets  # noqa: E402
from check_sigma_moments_feature import prepare  # noqa: E402
from check_validation import SEED  # noqa: E402

DEFAULT_SETS = ["wb97xd3_sig", "wb97xd3_KH_sig"]
_W = {}


def _init():
    df, y, base, _ = prepare()
    _W.update(y=y, anion=df.anion.to_numpy(), sets={n: df[c].to_numpy(float) for n, c in feature_sets(base).items()})


def _model(seed):
    return HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, random_state=seed)


def _fit(task):
    """task (set, seed, j, ks): the outer model without anion j, and for each k in ks the model without j and k,
    which predicts both j and k."""
    name, seed, j, ks = task
    X, y, an = _W["sets"][name], _W["y"], _W["anion"]
    out = {"outer": _model(seed).fit(X[an != j], y[an != j]).predict(X[an == j]), "pairs": {}}
    for k in ks:
        tr = (an != j) & (an != k)
        p = _model(seed).fit(X[tr], y[tr]).predict(X[(an == j) | (an == k)])
        out["pairs"][k] = p
    return task, out


def main():
    n_seeds, workers = arg("--seeds", 5), arg("--workers", 7)
    seeds = [SEED] + list(range(1, n_seeds))
    if "--summary" in sys.argv:  # recompute the summary from the saved per-fold table, no fitting
        t = pd.read_csv(os.path.join(OUT, "nested_selection.csv"))
        return summarize(t, [c.split("__")[1] for c in t.columns if c.startswith("outer_mae__")])
    df, y, base, _ = prepare()
    names = list(feature_sets(base)) if "--all-sets" in sys.argv else DEFAULT_SETS
    an = df.anion.to_numpy()
    anions = sorted(df.anion.unique())
    tasks = [(n, s, j, anions[i + 1:]) for s in seeds for n in names for i, j in enumerate(anions)]
    n_fits = sum(1 + len(t[3]) for t in tasks)
    print(f"{len(names)} sets x {len(seeds)} seeds x {len(anions)} anions: {n_fits} fits", flush=True)

    outer = {}  # (set, seed) -> out-of-fold predictions of the plain leave-one-anion-out
    inner = {}  # (set, seed, k) -> predictions for every row outside k by models trained without k
    for n in names:
        for s in seeds:
            outer[n, s] = np.full(len(y), np.nan)
            for k in anions:
                inner[n, s, k] = np.full(len(y), np.nan)
    t0, done = time.time(), 0
    with ProcessPoolExecutor(workers, initializer=_init) as ex:
        for f in as_completed([ex.submit(_fit, t) for t in tasks]):
            (n, s, j, _), out = f.result()
            outer[n, s][an == j] = out["outer"]
            for k, p in out["pairs"].items():
                rows = (an == j) | (an == k)
                full = np.full(len(y), np.nan)
                full[rows] = p
                inner[n, s, j][an == k] = full[an == k]  # outer fold j, inner hold-out k
                inner[n, s, k][an == j] = full[an == j]  # outer fold k, inner hold-out j
            done += 1
            if done % 10 == 0 or done == len(tasks):
                print(f"[{time.time() - t0:5.0f}s] {done}/{len(tasks)} tasks", flush=True)

    rows = []
    for s in seeds:
        for k in anions:
            r = {"seed": s, "anion": k, "rows": int((an == k).sum())}
            out_k = an != k
            for n in names:
                e = np.abs(inner[n, s, k] - y)
                assert not np.isnan(e[out_k]).any()
                r[f"inner_pooled__{n}"] = e[out_k].mean()
                r[f"inner_by_anion__{n}"] = pd.Series(e[out_k]).groupby(an[out_k]).mean().mean()
                r[f"outer_mae__{n}"] = np.abs(outer[n, s][an == k] - y[an == k]).mean()
            for crit in ("inner_pooled", "inner_by_anion"):
                c = min(names, key=lambda n: r[f"{crit}__{n}"])
                r[f"choice_{crit}"] = c
                r[f"nested_mae_{crit}"] = r[f"outer_mae__{c}"]
            rows.append(r)
    t = pd.DataFrame(rows)
    os.makedirs(OUT, exist_ok=True)
    t.to_csv(os.path.join(OUT, "nested_selection.csv"), index=False, float_format="%.5f")

    summarize(t, names)


def summarize(t, names):
    """Pooled MAE (over rows, the reported quantity) and anion-averaged MAE, per seed, from nested_selection.csv."""
    seeds = sorted(t.seed.unique())
    pooled = lambda c: t.groupby("seed")[[c, "rows"]].apply(lambda g: np.average(g[c], weights=g.rows))  # noqa: E731
    by_anion = lambda c: t.groupby("seed")[c].mean()  # noqa: E731
    cols = {f"fixed {n}": f"outer_mae__{n}" for n in names}
    cols.update({f"nested, {c}": f"nested_mae_{c}" for c in ("inner_pooled", "inner_by_anion")})
    summ = pd.DataFrame({(avg, k): f(c) for avg, f in (("pooled", pooled), ("anion-averaged", by_anion))
                         for k, c in cols.items()}).T
    summ["mean"], summ["sd"] = summ[seeds].mean(1), summ[seeds].std(1)
    summ.index.names = ["average", "procedure"]
    summ.to_csv(os.path.join(OUT, "nested_selection_summary.csv"), float_format="%.5f")
    print("\nLeave-one-anion-out MAE in x(CO2), per seed")
    print(summ.round(4).to_string())
    for crit in ("inner_pooled", "inner_by_anion"):
        print(f"\nChoices by {crit} ({len(seeds)} seeds x {t.anion.nunique()} folds):")
        print(t[f"choice_{crit}"].value_counts().to_string())
        mixed = t.groupby("anion")[f"choice_{crit}"].agg(lambda c: ", ".join(f"{v} {n}" for v, n in c.value_counts().items()))
        print("per outer fold:")
        print(mixed.to_string())


if __name__ == "__main__":
    main()
