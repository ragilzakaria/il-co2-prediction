"""Feature ladder (roadmap step 5.1), next rung: do ion-pair and anion-CO2 interaction energies help predict new anions
on top of the Phase 5 set?

Features (step 3.5, calculations/ion_pairs/results/results_current.tsv, wB97X-D3/def2-TZVPD on r2SCAN-3c structures,
monomers at the complex geometry, no counterpoise; checked against coupled cluster, README there):
  E_pair   cation-anion interaction energy of the IL's ion pair, kJ/mol (one value per IL, 110)
  E_co2    anion-CO2 interaction energy, kJ/mol (one value per anion, 23)

Sets, gradient boosting with the settings of check_seed_spread.py, leave-one-anion-out, 5 seeds:
  phase5               the Phase 5 set (check_sigma_moments_feature.phase5_cols)
  phase5 + pair        + E_pair
  phase5 + co2         + E_co2
  phase5 + pair + co2  + both
Null models (seed 42, --draws each): E_pair permuted among the 110 ILs, or E_co2 permuted among the 23 anions, so the
column keeps its values but loses its chemistry. A real gain must beat the shuffled draws, not only the seed spread
(0.0003-0.0004) and the column-order effect (about 0.0005, baselines/README.md).

Output: paper/data/ionpair_feature_seeds.csv     pooled and anion-averaged MAE per set and seed
        paper/data/ionpair_feature_null.csv      per draw: pooled, anion-averaged and per-anion MAE
        paper/data/ionpair_feature_summary.csv   per anion: MAE of each set (seed mean), null 5-95 % band

Run from the repository root:
    python scripts/check_ionpair_feature.py [--seeds 5] [--draws 15] [--workers 7]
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
from check_cosmors_feature import OUT, ROOT, arg  # noqa: E402
from check_sigma_moments_feature import phase5_cols, prepare  # noqa: E402
from check_validation import SEED  # noqa: E402

RESULTS = os.path.join(ROOT, "calculations", "ion_pairs", "results", "results_current.tsv")
SETS = {"phase5": [], "phase5_pair": ["E_pair"], "phase5_co2": ["E_co2"], "phase5_pair_co2": ["E_pair", "E_co2"]}
_W = {}


def load():
    df, y, base, _ = prepare()
    r = pd.read_csv(RESULTS, sep="\t")
    pair = r[r.kind == "pair"].set_index(["host", "guest"]).E_int_kJmol
    co2 = r[r.kind == "co2"].set_index("host").E_int_kJmol
    df["E_pair"] = [pair[(c, a)] for c, a in zip(df.cation, df.anion)]
    df["E_co2"] = df.anion.map(co2)
    assert df[["E_pair", "E_co2"]].notna().all().all()
    return df, y, phase5_cols(base)


def _init():
    _W["df"], _W["y"], _W["p5"] = load()


def _fit(task):
    """task: (set, seed, draw); draw None = real values, ("pair", k) or ("co2", k) = that column permuted (draw k)."""
    name, seed, draw = task
    df, y = _W["df"], _W["y"]
    d = df
    if draw is not None:
        kind, k = draw
        rng = np.random.default_rng(1000 + k)
        d = df.copy()
        if kind == "pair":
            ils = df.groupby(["cation", "anion"]).E_pair.first()
            perm = pd.Series(rng.permutation(ils.to_numpy()), index=ils.index)
            d["E_pair"] = [perm[(c, a)] for c, a in zip(df.cation, df.anion)]
        else:
            an = df.groupby("anion").E_co2.first()
            d["E_co2"] = df.anion.map(pd.Series(rng.permutation(an.to_numpy()), index=an.index))
    X = d[_W["p5"] + SETS[name]].to_numpy(float)
    oof = np.zeros_like(y)
    for tr, te in LeaveOneGroupOut().split(X, y, df.anion):
        m = HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, random_state=seed)
        oof[te] = m.fit(X[tr], y[tr]).predict(X[te])
    per = pd.Series(np.abs(oof - y)).groupby(df.anion.to_numpy()).mean()
    return task, per, np.abs(oof - y).mean()


def main():
    n_seeds, draws, workers = arg("--seeds", 5), arg("--draws", 15), arg("--workers", 7)
    seeds = [SEED] + list(range(1, n_seeds))
    tasks = [(n, s, None) for s in seeds for n in SETS]
    tasks += [("phase5_pair", SEED, ("pair", k)) for k in range(draws)]
    tasks += [("phase5_co2", SEED, ("co2", k)) for k in range(draws)]
    t0, res = time.time(), {}
    with ProcessPoolExecutor(workers, initializer=_init) as ex:
        for f in as_completed([ex.submit(_fit, t) for t in tasks]):
            task, per, pooled = f.result()
            res[task] = (per, pooled)
            print(f"[{time.time() - t0:5.0f}s] {len(res):2d}/{len(tasks)} {task}: {pooled:.4f}", flush=True)

    os.makedirs(OUT, exist_ok=True)
    real = pd.DataFrame([dict(set=n, seed=s, pooled=p, anion_avg=per.mean())
                         for (n, s, d), (per, p) in res.items() if d is None]).sort_values(["set", "seed"])
    real.to_csv(os.path.join(OUT, "ionpair_feature_seeds.csv"), index=False, float_format="%.5f")
    null = pd.DataFrame([dict(shuffled=d[0], draw=d[1], pooled=p, anion_avg=per.mean(), **per.to_dict())
                         for (n, s, d), (per, p) in res.items() if d is not None]).sort_values(["shuffled", "draw"])
    null.to_csv(os.path.join(OUT, "ionpair_feature_null.csv"), index=False, float_format="%.5f")

    anions = sorted(res[("phase5", SEED, None)][0].index)
    s = pd.DataFrame({n: pd.concat([res[(n, sd, None)][0] for sd in seeds], axis=1).mean(1) for n in SETS})
    s.insert(0, "n_points", _rows_per_anion())
    for n, kind in (("phase5_pair", "pair"), ("phase5_co2", "co2")):
        base42 = res[("phase5", SEED, None)][0]
        eff42 = res[(n, SEED, None)][0] - base42
        band = null[null.shuffled == kind][anions].sub(base42, axis=1)
        s[f"effect_{kind}_seed42"] = eff42
        s[f"null_{kind}_p05"], s[f"null_{kind}_p95"] = band.quantile(0.05), band.quantile(0.95)
        s[f"outside_{kind}"] = np.where(eff42 < s[f"null_{kind}_p05"], "better",
                                        np.where(eff42 > s[f"null_{kind}_p95"], "worse", ""))
    s.reset_index().rename(columns={"index": "anion"}).to_csv(
        os.path.join(OUT, "ionpair_feature_summary.csv"), index=False, float_format="%.4f")

    t = real.groupby("set")[["pooled", "anion_avg"]].agg(["mean", "std"]).loc[list(SETS)]
    print("\nLeave-one-anion-out MAE in x(CO2) over seeds", seeds)
    print(t.round(4).to_string())
    for n, kind in (("phase5_pair", "pair"), ("phase5_co2", "co2")):
        r42 = res[(n, SEED, None)][1]
        nb = null[null.shuffled == kind]
        print(f"\n{n} seed 42: pooled {r42:.4f} (phase5 {res[('phase5', SEED, None)][1]:.4f}); shuffled {kind}: "
              f"mean {nb.pooled.mean():.4f}, range {nb.pooled.min():.4f}-{nb.pooled.max():.4f} ({len(nb)} draws), "
              f"real better than {(nb.pooled > r42).mean():.0%}")
        print(f"  anion-averaged: real {res[(n, SEED, None)][0].mean():.4f}, shuffled mean {nb.anion_avg.mean():.4f}, "
              f"range {nb.anion_avg.min():.4f}-{nb.anion_avg.max():.4f}")
        print(f"  better than the noise band: {list(s.index[s[f'outside_{kind}'] == 'better'])}")
        print(f"  worse than the noise band:  {list(s.index[s[f'outside_{kind}'] == 'worse'])}")


def _rows_per_anion():
    df, _, _ = load()
    return df.groupby("anion").size()


if __name__ == "__main__":
    main()
