"""Roadmap step 5.2: compare the modern baselines (baselines/results/, from the GPU runs) with our
gradient boosting on physics features, on the same leave-one-anion-out folds.

Reference: gradient boosting on the Phase 5 set, wB97X-D3 + counts + ln K_H + sigma-moments, 5 seeds
(paper/data/physics_law_seeds.csv and physics_law_by_anion.csv, column "boosting"; pooled 0.0368, mean
per-anion 0.0462).

For every baseline (all seeds found): pooled MAE (mean and spread over seeds), mean per-anion MAE, the
number of anions where it beats the reference, and a Wilcoxon signed-rank test over the 23 anions
(per-anion MAE averaged over seeds). Only complete runs (all 23 anions) are compared; smoke runs skipped.

Output: paper/data/baselines_summary.csv, paper/data/baselines_by_anion.csv

Run from the repository root:
    python scripts/compare_baselines.py
"""
import glob
import os
import re

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "baselines", "results")
OUT = os.path.join(ROOT, "paper", "data")
REF = "gb_physics"


def main():
    data = pd.read_csv(os.path.join(ROOT, "baselines", "inputs", "data.csv"), usecols=["row", "anion", "y"])
    conf = pd.read_csv(os.path.join(OUT, "conformal_predictions.csv"))
    assert (conf.anion.to_numpy() == data.anion.to_numpy()).all()
    assert np.abs(conf.y.to_numpy() - data.y.to_numpy()).max() < 1e-4, "row order differs from paper/data"

    seeds_ref = pd.read_csv(os.path.join(OUT, "physics_law_seeds.csv")).query("method == 'boosting'")
    by_ref = pd.read_csv(os.path.join(OUT, "physics_law_by_anion.csv")).set_index("anion")
    pooled = {REF: seeds_ref.pooled.to_list()}
    per = {REF: by_ref.boosting}

    runs = {}
    for f in sorted(glob.glob(os.path.join(RES, "*__seed*.csv"))):
        name, seed = re.match(r"(.+)__seed(\d+)\.csv", os.path.basename(f)).groups()
        if name.endswith("_smoke"):
            continue
        r = pd.read_csv(f)
        if r.anion.nunique() < data.anion.nunique():
            print(f"skipped (incomplete, {r.anion.nunique()} anions): {os.path.basename(f)}")
            continue
        assert np.abs(r.y.to_numpy() - data.y.iloc[r.row].to_numpy()).max() < 1e-4, f
        runs.setdefault(name, {})[int(seed)] = r
    for name, rs in runs.items():
        pooled[name] = [np.abs(r.pred - r.y).mean() for r in rs.values()]
        per[name] = pd.concat([(r.pred - r.y).abs().groupby(r.anion).mean() for r in rs.values()], axis=1).mean(1)

    by = pd.DataFrame(per)
    by.insert(0, "n_points", data.groupby("anion").size())
    rows = []
    for name in pooled:
        d = by[name] - by[REF]
        p = wilcoxon(by[name], by[REF]).pvalue if name != REF else np.nan
        rows.append(dict(method=name, seeds=len(pooled[name]), pooled=np.mean(pooled[name]),
                         pooled_sd=np.std(pooled[name], ddof=1) if len(pooled[name]) > 1 else np.nan,
                         mean_per_anion=by[name].mean(), anions_better=int((d < 0).sum()),
                         median_diff=d.median(), wilcoxon_p=p))
    summ = pd.DataFrame(rows)
    os.makedirs(OUT, exist_ok=True)
    summ.to_csv(os.path.join(OUT, "baselines_summary.csv"), index=False, float_format="%.5f")
    by.rename_axis("anion").reset_index().to_csv(os.path.join(OUT, "baselines_by_anion.csv"), index=False,
                                                 float_format="%.4f")
    print(summ.round(4).to_string(index=False))
    print("\nper-anion MAE (mean over seeds):")
    print(by.round(4).sort_values(REF, ascending=False).to_string())


if __name__ == "__main__":
    main()
