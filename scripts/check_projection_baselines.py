"""Roadmap steps 5.2 + 5.4 (paper outline gap S1): does the Henry-law projection also improve the other models,
in particular TabPFN, the best model per anion so far?

The projection of check_physics_law.py, applied to the stored leave-one-anion-out predictions in baselines/results/:
for every IL the henry law (f = K_H(T) x exp(b x + c x^2), ln K_H = h0 + h1 tau) is fitted to the model's predictions
at the conditions asked for (no measured x is used), and the law's values are the projected predictions.
Methods (5 seeds each):
  gb_phase5                our gradient boosting on the Phase 5 set; the check that this reproduces
                           check_physics_law.py (physics_law_seeds.csv, projected_henry)
  tabpfn_<set>             TabPFN on four feature sets (counts, wb97xd3, wb97xd3_sigma, phase5)
  gb_mace-omol_mean_pca16  gradient boosting on 16 MACE-OMOL components per ion
  avg_gb_mace-omol         the 50/50 average of gb_phase5 and gb_mace-omol_mean_pca16 (weight fixed in advance)

Per method: pooled MAE before and after (mean and SD over seeds; seeds improved); per anion (MAE averaged over seeds)
before and after, anions improved and a Wilcoxon signed-rank test over the 23 anions; the same against the projected
boosting (our main model); Henry constants of the 17 Palomar et al. 2011 ILs from the seed-42 projection against
experiment.

Output: paper/data/projection_baselines_summary.csv  one row per method
        paper/data/projection_baselines_by_anion.csv per anion and method: MAE before and after (seed mean)
        paper/data/projection_baselines_palomar.csv  projected K_H per Palomar IL and method, seed 42

Run from the repository root (needs baselines/results/ from the GPU runs):
    python scripts/check_projection_baselines.py [--workers 6]
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_cosmors_feature import OUT, ROOT, arg  # noqa: E402
from check_physics_law import PALOMAR, HenryLaw, fit_law, inv_t  # noqa: E402
from check_sigma_moments_feature import prepare  # noqa: E402
from check_validation import SEED  # noqa: E402
from co2_fugacity import fugacity  # noqa: E402

RES = os.path.join(ROOT, "baselines", "results")
SEEDS = [SEED, 1, 2, 3, 4]
REF = "gb_phase5"
METHODS = {  # name -> stems averaged with equal weight
    "gb_phase5": ["gb_phase5"],
    "tabpfn_counts": ["tabpfn_counts"],
    "tabpfn_wb97xd3": ["tabpfn_wb97xd3"],
    "tabpfn_wb97xd3_sigma": ["tabpfn_wb97xd3_sigma"],
    "tabpfn_phase5": ["tabpfn_phase5"],
    "gb_mace-omol_mean_pca16": ["gb_mace-omol_mean_pca16"],
    "avg_gb_mace-omol": ["gb_phase5", "gb_mace-omol_mean_pca16"],
}
LAW = HenryLaw()
_W = {}


def _init(lnf, it, groups):
    _W.update(lnf=lnf, it=it, groups=groups)


def _project(task):
    """Henry law fitted per IL to one prediction vector; returns the projected vector and the parameters."""
    key, pred = task
    lnf, it = _W["lnf"], _W["it"]
    out, params = np.zeros(len(pred)), {}
    for il, idx in _W["groups"]:
        th = params[il] = fit_law(LAW, np.clip(pred[idx], 0, 1), lnf[idx], it[idx], robust=False)
        out[idx] = LAW.predict(th, lnf[idx], it[idx])
    return key, out, params


def load(stem, seed, y, anion):
    p = pd.read_csv(os.path.join(RES, f"{stem}__seed{seed}.csv"))
    assert len(p) == len(y) and (np.sort(p.row.to_numpy()) == np.arange(len(y))).all(), f"{stem} seed {seed}: rows"
    p = p.set_index("row").sort_index()
    assert (p.anion.to_numpy() == anion).all() and np.abs(p.y.to_numpy() - y).max() < 1e-4, f"{stem}: row order"
    return p.pred.to_numpy(float)


def main():
    workers = arg("--workers", 6)
    df, y, _, _ = prepare()
    g = df.anion.to_numpy()
    T, P = df.Temperature_K.to_numpy(), df.Pressure_kPa.to_numpy()
    lnf, it = np.log(fugacity(T, P)[1] / 1000), inv_t(T)
    groups = list(df.groupby("IL").indices.items())

    raw = {(m, s): np.mean([load(st, s, y, g) for st in stems], axis=0) for m, stems in METHODS.items() for s in SEEDS}
    t0, proj, par42 = time.time(), {}, {}
    with ProcessPoolExecutor(workers, initializer=_init, initargs=(lnf, it, groups)) as ex:
        for key, p, params in ex.map(_project, raw.items()):
            proj[key] = p
            if key[1] == SEED:
                par42[key[0]] = params
    print(f"{len(raw)} projections in {time.time() - t0:.0f}s")

    ref = pd.read_csv(os.path.join(OUT, "physics_law_seeds.csv")).query("method == 'projected_henry'")
    ref = ref.set_index("seed").pooled
    mine = pd.Series({s: np.abs(proj[(REF, s)] - y).mean() for s in SEEDS})
    print(f"check, projected gb_phase5 against physics_law_seeds.csv: max |diff| {np.abs(mine - ref[mine.index]).max():.6f}")
    assert np.abs(mine - ref[mine.index]).max() < 1e-4, "does not reproduce check_physics_law.py"

    def per_anion(preds):
        return pd.concat([pd.Series(np.abs(p - y)).groupby(g).mean() for p in preds], axis=1).mean(1)

    by = {"n_points": df.groupby("anion").size()}
    for m in METHODS:
        by[f"{m}"] = per_anion([raw[(m, s)] for s in SEEDS])
        by[f"{m}_projected"] = per_anion([proj[(m, s)] for s in SEEDS])
    by = pd.DataFrame(by)
    ref_proj = by[f"{REF}_projected"]

    pal = pd.read_csv(PALOMAR).dropna(subset=["KH_CO2_exp_MPa"])
    il_of = {(c, a): il for il, c, a in df.groupby("IL")[["cation", "anion"]].first().itertuples()}
    pal = pal[[(c, a) in il_of for c, a in zip(pal.cation, pal.anion)]]
    pal_rows, rows = [], []
    for m in METHODS:
        for r in pal.itertuples():
            pal_rows.append(dict(method=m, cation=r.cation, anion=r.anion, T_K=r.T_K, KH_exp_MPa=r.KH_CO2_exp_MPa,
                                 KH_MPa=LAW.henry(par42[m][il_of[(r.cation, r.anion)]], r.T_K)))
        d = pd.DataFrame([x for x in pal_rows if x["method"] == m])
        ratio = d.KH_MPa / d.KH_exp_MPa
        before = np.array([np.abs(raw[(m, s)] - y).mean() for s in SEEDS])
        after = np.array([np.abs(proj[(m, s)] - y).mean() for s in SEEDS])
        a0, a1 = by[m], by[f"{m}_projected"]
        diff_ref = a1 - ref_proj
        rows.append(dict(
            method=m, pooled=before.mean(), pooled_sd=before.std(ddof=1), pooled_projected=after.mean(),
            pooled_projected_sd=after.std(ddof=1), seeds_improved=int((after < before).sum()),
            mean_per_anion=a0.mean(), mean_per_anion_projected=a1.mean(), anions_improved=int((a1 < a0).sum()),
            wilcoxon_p_projection=wilcoxon(a1, a0).pvalue,
            anions_better_than_ref_projected=int((diff_ref < 0).sum()),
            wilcoxon_p_vs_ref_projected=(wilcoxon(a1, ref_proj).pvalue if m != REF else np.nan),
            palomar_spearman=spearmanr(d.KH_MPa, d.KH_exp_MPa)[0], palomar_ratio_median=ratio.median(),
            palomar_mean_abs_log10=np.abs(np.log10(ratio)).mean()))
    summ = pd.DataFrame(rows)
    os.makedirs(OUT, exist_ok=True)
    summ.to_csv(os.path.join(OUT, "projection_baselines_summary.csv"), index=False, float_format="%.5f")
    by.rename_axis("anion").reset_index().to_csv(os.path.join(OUT, "projection_baselines_by_anion.csv"), index=False,
                                                 float_format="%.4f")
    pd.DataFrame(pal_rows).to_csv(os.path.join(OUT, "projection_baselines_palomar.csv"), index=False,
                                  float_format="%.3f")

    pd.set_option("display.width", 250)
    print("\npooled and per-anion MAE before -> after the Henry-law projection (5 seeds):")
    print(summ.round(4).to_string(index=False))
    print("\nper anion, seed mean (before / projected):")
    show = by[["n_points"] + [c for m in ("gb_phase5", "tabpfn_phase5", "avg_gb_mace-omol") for c in (m, f"{m}_projected")]]
    print(show.round(4).sort_values("n_points", ascending=False).to_string())


if __name__ == "__main__":
    main()
