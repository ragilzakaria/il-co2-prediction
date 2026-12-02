"""Roadmap step 5.4, first physics constraint: should x(CO2) be forced to rise with pressure and fall with
temperature?

The data obey both almost everywhere: within an isotherm (same data set, same T), 98 % of pressure steps
raise x(CO2) and only 53 of 8950 steps drop by more than 0.01; at about the same pressure, 98.5 % of
temperature steps lower it. Gradient boosting can enforce this exactly with monotonic constraints
(HistGradientBoostingRegressor monotonic_cst: +1 for pressure, -1 for temperature).

Model: gradient boosting on σ-moments + ln K_H + wB97X-D3 + counts (the Phase 5 set), leave-one-anion-out,
curated dataset; constraints none, P, T and P+T; seeds 42, 1, 2, 3, 4 (the seed only changes the
early-stopping split).

Physics check of the unconstrained model (seed 42, every held-out-anion model): for every IL of the
held-out anion
  pressure curves  at each measured temperature (1 K bins), 25 pressures log-spaced over that IL's
                   measured range; a curve "violates" when it drops by more than 0.01 below its own
                   running maximum
  temperature curves  at each measured pressure (5 % bins), 15 temperatures over that IL's measured
                   range; a curve violates when it rises by more than 0.01 above its running minimum

Output: paper/data/monotonic_seeds.csv      pooled MAE per constraint and seed
        paper/data/monotonic_by_anion.csv   per anion: MAE per constraint (mean over seeds)
        paper/data/monotonic_violations.csv per constraint (seed 42): curves and violating curves

Run from the repository root:
    python scripts/check_monotonic.py [--seeds 5] [--workers 7]
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import LeaveOneGroupOut

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_cosmors_feature import OUT, arg  # noqa: E402
from check_sigma_moments_feature import phase5_cols, prepare  # noqa: E402
from check_validation import SEED  # noqa: E402

CONSTRAINTS = {"none": {}, "P": {"Pressure_kPa": 1}, "T": {"Temperature_K": -1},
               "PT": {"Pressure_kPa": 1, "Temperature_K": -1}}
TOL = 0.01
_W = {}


def _init():
    df, y, base, _ = prepare()
    cols = phase5_cols(base)
    _W.update(df=df, y=y, cols=cols, X=df[cols].to_numpy(float))


def curves(df, cols, a):
    """Pressure and temperature curves for the ILs of anion a: list of (kind, X grid, IL)."""
    iT, iP = cols.index("Temperature_K"), cols.index("Pressure_kPa")
    out = []
    for il, d in df[df.anion == a].groupby("IL"):
        row = d[cols].iloc[0].to_numpy(float)
        for T, dt in d.groupby(d.Temperature_K.round(0)):
            lo, hi = dt.Pressure_kPa.min(), dt.Pressure_kPa.max()
            if hi > lo * 1.05:
                X = np.tile(row, (25, 1))
                X[:, iT], X[:, iP] = T, np.geomspace(lo, hi, 25)
                out.append(("P", X, il))
        tlo, thi = d.Temperature_K.min(), d.Temperature_K.max()
        if thi - tlo >= 5:
            for _, dp in d.groupby(np.round(np.log(d.Pressure_kPa) / np.log(1.05))):
                X = np.tile(row, (15, 1))
                X[:, iT], X[:, iP] = np.linspace(tlo, thi, 15), dp.Pressure_kPa.median()
                out.append(("T", X, il))
    return out


def violates(kind, p):
    if kind == "P":
        return (np.maximum.accumulate(p) - p).max() > TOL
    return (p - np.minimum.accumulate(p)).max() > TOL


def _fit(task):
    name, seed = task
    df, y, X, cols = _W["df"], _W["y"], _W["X"], _W["cols"]
    cst = [CONSTRAINTS[name].get(c, 0) for c in cols]
    oof = np.zeros_like(y)
    counts = {"P": [0, 0], "T": [0, 0]}
    for tr, te in LeaveOneGroupOut().split(X, y, df.anion):
        m = HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, random_state=seed,
                                          monotonic_cst=cst).fit(X[tr], y[tr])
        oof[te] = m.predict(X[te])
        if seed == SEED:
            for kind, Xg, _ in curves(df, cols, df.anion.iloc[te[0]]):
                counts[kind][0] += 1
                counts[kind][1] += violates(kind, m.predict(Xg))
    err = pd.Series(np.abs(oof - y)).groupby(df.anion.to_numpy()).mean()
    return task, err, np.abs(oof - y).mean(), counts if seed == SEED else None


def main():
    n_seeds, workers = arg("--seeds", 5), arg("--workers", 7)
    seeds = [SEED] + list(range(1, n_seeds))
    tasks = [(c, s) for s in seeds for c in CONSTRAINTS]
    t0, res = time.time(), {}
    with ProcessPoolExecutor(workers, initializer=_init) as ex:
        for f in as_completed([ex.submit(_fit, t) for t in tasks]):
            task, err, pooled, counts = f.result()
            res[task] = (err, pooled, counts)
            print(f"[{time.time() - t0:5.0f}s] {len(res):2d}/{len(tasks)} {task[0]} seed {task[1]}: {pooled:.4f}",
                  flush=True)

    os.makedirs(OUT, exist_ok=True)
    seeds_t = pd.DataFrame([dict(constraint=c, seed=s, pooled=res[(c, s)][1]) for c, s in tasks])
    seeds_t.to_csv(os.path.join(OUT, "monotonic_seeds.csv"), index=False, float_format="%.5f")
    by = pd.DataFrame({c: pd.concat([res[(c, s)][0] for s in seeds], axis=1).mean(1) for c in CONSTRAINTS})
    df, _, _, _ = prepare()
    by.insert(0, "n_points", df.groupby("anion").size())
    by.rename_axis("anion").reset_index().to_csv(os.path.join(OUT, "monotonic_by_anion.csv"), index=False,
                                                 float_format="%.4f")
    v = pd.DataFrame([dict(constraint=c, P_curves=res[(c, SEED)][2]["P"][0], P_violating=res[(c, SEED)][2]["P"][1],
                           T_curves=res[(c, SEED)][2]["T"][0], T_violating=res[(c, SEED)][2]["T"][1])
                      for c in CONSTRAINTS])
    v.to_csv(os.path.join(OUT, "monotonic_violations.csv"), index=False)

    print("\npooled leave-one-anion-out MAE over seeds", seeds)
    s = seeds_t.groupby("constraint", sort=False).pooled.agg(["mean", "std", "min", "max"])
    wins = seeds_t.pivot(index="seed", columns="constraint", values="pooled")
    for c in CONSTRAINTS:
        s.loc[c, "better_than_none_seeds"] = (wins[c] < wins["none"]).sum()
    print(s.round(4).to_string())
    print("\nphysics violations, seed 42 (curves dropping/rising by more than %.2f):" % TOL)
    print(v.to_string(index=False))
    print("\nper anion (mean over seeds), change against none:")
    d = by[list(CONSTRAINTS)[1:]].sub(by["none"], axis=0)
    print(by[["n_points", "none"]].join(d.add_suffix("_minus_none")).round(4).sort_values("none", ascending=False)
          .to_string())


if __name__ == "__main__":
    main()
