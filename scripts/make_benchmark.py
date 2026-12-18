"""Roadmap step 5.5: write the benchmark release into benchmark/ (read by benchmark/ilco2bench.py; see
benchmark/README.md).

points.csv         the 12,026 measurements of x(CO2) in the IL-rich liquid (curated ILThermo dataset,
                   data/processed/model_dataset_curated.csv) in the row order of every paper/data table, with the
                   ILThermo set id, the publication (verified DOI), the method, the original unit and the kind of
                   pressure
ions.csv, ions/    the 62 ions: name, SMILES, r2SCAN-3c geometry, and the per-ion features: atom counts, r2SCAN-3c
                   and wB97X-D3 descriptors, COSMO-RS sigma-moments, anion-CO2 interaction energy
ils.csv            the 110 ILs: ln K_H (openCOSMO-RS, 25 C) and the cation-anion interaction energy
feature_sets.json  the feature levels (column lists in the order our models use them), the kind of every column
                   (state, cation, anion, il) and the column groups used by the null test
splits.csv         fold id of every row for the five splits
results/           reference gradient boosting on every level and split (seed 42; seeds 42, 1-4 for leave-one-anion-
                   out), its leave-one-anion-out predictions (seed 42), and the modern baselines of step 5.2

Checks: every level's feature matrix equals the one our scripts build (check_sigma_moments_feature.prepare and
check_ionpair_feature); the row order is that of baselines/inputs/data.csv and paper/data/conformal_predictions.csv;
the group splits keep each group in one fold; the reference reproduces the published leave-one-anion-out MAE of
every level that has one (paper/data/seed_spread.csv, ionpair_feature_seeds.csv) seed by seed.

Run from the repository root (fits spread over --workers processes, one thread each):
    python scripts/make_benchmark.py [--seeds 5] [--workers 7] [--skip-reference]
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import json
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold, KFold, LeaveOneGroupOut

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_cosmors_feature import arg  # noqa: E402
from check_descriptor_noise import PROPS  # noqa: E402
from check_ionpair_feature import RESULTS  # noqa: E402
from check_sigma_moments_feature import phase5_cols, prepare, sig_cols  # noqa: E402
from check_validation import DFT, N_FOLDS, SEED, STATE  # noqa: E402
from cosmors_sigma_moments import MOMENTS  # noqa: E402
from export_baseline_inputs import write_ions  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH = os.path.join(ROOT, "benchmark")
PAPER = os.path.join(ROOT, "paper", "data")
sys.path.insert(0, BENCH)
import ilco2bench as B  # noqa: E402

INFO = ["pressure_kind", "set_id", "exp_method", "original_unit", "solubility_uncertainty", "ref_year",
        "ref_citation", "ref_doi"]
DESCRIPTIONS = {
    "counts": "T, P and the atom counts of both ions",
    "counts_KH": "counts + ln K_H (openCOSMO-RS, per IL)",
    "counts_sigma": "counts + COSMO-RS sigma-moments of both ions",
    "r2scan3c": "T, P, r2SCAN-3c ion descriptors and counts",
    "wb97xd3": "T, P, wB97X-D3 ion descriptors and counts",
    "wb97xd3_KH": "wb97xd3 + ln K_H",
    "wb97xd3_sigma": "wb97xd3 + sigma-moments",
    "phase5": "wb97xd3 + ln K_H + sigma-moments (our main set)",
    "phase5_ionpair": "phase5 + cation-anion and anion-CO2 interaction energies",
}
# published pooled leave-one-anion-out MAE per seed: (table, name in that table)
PUBLISHED = {"counts": ("seed_spread", "counts"), "counts_KH": ("seed_spread", "counts_KH"),
             "counts_sigma": ("seed_spread", "counts_sig"), "wb97xd3": ("seed_spread", "wb97xd3"),
             "wb97xd3_KH": ("seed_spread", "wb97xd3_KH"), "wb97xd3_sigma": ("seed_spread", "wb97xd3_sig"),
             "phase5": ("seed_spread", "wb97xd3_KH_sig"), "phase5_ionpair": ("ionpair_feature_seeds", "phase5_pair_co2")}


def source():
    """The curated dataset with every feature, and our own column lists of each level."""
    df, y, base, _ = prepare()
    df = df.reset_index(drop=True)
    r = pd.read_csv(RESULTS, sep="\t")
    pair = r[r.kind == "pair"].set_index(["host", "guest"]).E_int_kJmol
    co2 = r[r.kind == "co2"].set_index("host").E_int_kJmol
    df["E_pair"] = [pair[(c, a)] for c, a in zip(df.cation, df.anion)]
    df["E_co2"] = df.anion.map(co2)
    counts = [c for c in base["counts"] if c not in STATE]
    ours = {"counts": base["counts"], "counts_KH": base["counts"] + ["lnKH"],
            "counts_sigma": base["counts"] + sig_cols(), "r2scan3c": STATE + DFT + counts,
            "wb97xd3": base["wb97xd3"], "wb97xd3_KH": base["wb97xd3_KH"],
            "wb97xd3_sigma": base["wb97xd3"] + sig_cols(), "phase5": phase5_cols(base),
            "phase5_ionpair": phase5_cols(base) + ["E_pair", "E_co2"]}
    assert set(ours) == set(DESCRIPTIONS)
    return df, y, counts, ours


def rename_map(counts):
    """Our column name -> benchmark column name."""
    m = {"Temperature_K": "T_K", "Pressure_kPa": "P_kPa", "lnKH": "lnKH_cosmors", "E_pair": "E_pair_kJmol",
         "E_co2": "anion_E_co2_kJmol"}
    for side in ("cation", "anion"):
        for p in PROPS:
            m[f"{side}_{p}"] = f"{side}_r2scan3c_{p}"
            m[f"{side}_{p}__wb"] = f"{side}_wb97xd3_{p}"
    m.update({c: c for c in counts + sig_cols()})
    assert len(set(m.values())) == len(m)
    return m


def per_ion(df, side, cols):
    """One value per ion of the given side for each source column (checked constant within the ion)."""
    g = df.groupby(side)
    n = g[list(cols)].nunique(dropna=False)
    assert (n <= 1).all().all(), f"{side} column varies within an ion: {n.columns[(n > 1).any()].tolist()}"
    return g[list(cols)].first().rename(columns=cols)


def write_files(df, y, counts, ours):
    if os.path.isdir(os.path.join(BENCH, "ions")):
        shutil.rmtree(os.path.join(BENCH, "ions"))
    n = len(df)

    pts = pd.DataFrame({"row": np.arange(n), "IL": df.IL, "cation": df.cation, "anion": df.anion,
                        "T_K": df.Temperature_K, "P_kPa": df.Pressure_kPa, "x_CO2": y})
    pts = pd.concat([pts, df[INFO]], axis=1)
    pts.to_csv(os.path.join(BENCH, "points.csv"), index=False)

    ions = write_ions(df, BENCH).drop(columns="candidate").set_index("ion")
    elements = sorted({c.split("_num_")[1] for c in counts})
    tabs = []
    for side in ("cation", "anion"):
        cols = {f"{side}_num_{e}": f"num_{e}" for e in elements}
        cols.update({f"{side}_{p}": f"r2scan3c_{p}" for p in PROPS})
        cols.update({f"{side}_{p}__wb": f"wb97xd3_{p}" for p in PROPS})
        cols.update({f"{side}_sig_{m}": f"sig_{m}" for m in MOMENTS})
        if side == "anion":
            cols["E_co2"] = "E_co2_kJmol"
        t = per_ion(df, side, cols)
        t.insert(0, "name", df.groupby(side)[f"{side}_ion_name"].first())
        tabs.append(t)
    desc = pd.concat(tabs)
    assert desc.index.is_unique and set(desc.index) == set(ions.index)
    ions = ions.join(desc)
    ions = ions[["kind", "name", "smiles", "charge", "n_atoms", "xyz"] + [c for c in desc if c != "name"]]
    ions.reset_index().to_csv(os.path.join(BENCH, "ions.csv"), index=False)

    ils = per_ion(df.assign(key=df.IL), "key", {"cation": "cation", "anion": "anion", "lnKH": "lnKH_cosmors",
                                                 "E_pair": "E_pair_kJmol"})
    ils.insert(2, "n_points", df.groupby("IL").size())
    ils.rename_axis("IL").reset_index().to_csv(os.path.join(BENCH, "ils.csv"), index=False)

    m = rename_map(counts)
    levels = {k: {"description": DESCRIPTIONS[k], "columns": [m[c] for c in v]} for k, v in ours.items()}
    allcols = list(dict.fromkeys(c for v in levels.values() for c in v["columns"]))
    kind = {c: "state" if c in ("T_K", "P_kPa") else "cation" if c.startswith("cation_") else
            "anion" if c.startswith("anion_") else "il" for c in allcols}
    groups = {"counts": [m[c] for c in counts], "r2scan3c": [m[c] for c in DFT],
              "wb97xd3": [m[f"{c}__wb"] for c in DFT], "sigma": sig_cols(), "lnKH": ["lnKH_cosmors"],
              "E_pair": ["E_pair_kJmol"], "E_co2": ["anion_E_co2_kJmol"],
              "ionpair": ["E_pair_kJmol", "anion_E_co2_kJmol"]}
    with open(os.path.join(BENCH, "feature_sets.json"), "w") as f:
        json.dump({"target": "x_CO2", "levels": levels, "column_kind": kind, "groups": groups}, f, indent=1)

    il, cat, an = (df[c].to_numpy() for c in ("IL", "cation", "anion"))

    def ids(split):
        f = np.full(n, -1)
        for k, (_, te) in enumerate(split):
            f[te] = k
        assert (f >= 0).all()
        return f

    sp = pd.DataFrame({"row": np.arange(n),
                       "leave_one_anion_out": ids(LeaveOneGroupOut().split(il, groups=an)),
                       "leave_anion_out_5fold": ids(GroupKFold(N_FOLDS).split(il, groups=an)),
                       "leave_cation_out_5fold": ids(GroupKFold(N_FOLDS).split(il, groups=cat)),
                       "leave_IL_out_5fold": ids(GroupKFold(N_FOLDS).split(il, groups=il)),
                       "pointwise_5fold": ids(KFold(N_FOLDS, shuffle=True, random_state=SEED).split(il))})
    assert list(sp.columns[1:]) == list(B.SPLITS)
    sp.to_csv(os.path.join(BENCH, "splits.csv"), index=False)
    return m


def check_files(df, y, ours, m):
    for c in (B.meta, B.points, B.table, B._splits):
        c.cache_clear()
    for level, cols in ours.items():
        X, yb, _ = B.load(level)
        assert list(X.columns) == [m[c] for c in cols], level
        assert np.array_equal(X.to_numpy(float), df[cols].to_numpy(float)), f"{level}: features differ"
    assert np.array_equal(yb.to_numpy(float), y)
    ref = os.path.join(ROOT, "baselines", "inputs", "data.csv")
    if os.path.exists(ref):
        d = pd.read_csv(ref, usecols=["anion", "IL", "y"])
        assert (d.anion.to_numpy() == B.points().anion.to_numpy()).all() and np.abs(d.y.to_numpy() - y).max() < 1e-12
    conf = pd.read_csv(os.path.join(PAPER, "conformal_predictions.csv"))
    assert (conf.anion.to_numpy() == B.points().anion.to_numpy()).all() and np.abs(conf.y.to_numpy() - y).max() < 1e-4
    t, sp = B.points(), B._splits()
    for split in B.SPLITS:
        if split != "pointwise_5fold":
            g = B.GROUP_OF[split]
            assert (sp[split].groupby(t[g]).nunique() == 1).all(), f"{split}: a {g} is split over folds"
    loao = sp.leave_one_anion_out.groupby(t.anion).first()
    assert (loao.to_numpy() == np.arange(len(loao))).all(), "LOAO fold k should be the k-th anion in sorted order"
    print("files checked: features equal our scripts' matrices for", len(ours), "levels; row order; splits")


def _run(task):
    level, split, seed = task
    pred = B.cross_val_predict(lambda: B.reference_model(seed), level, split)
    return task, pred


def reference(n_seeds, workers):
    seeds = [SEED] + list(range(1, n_seeds))
    tasks = [(lv, "leave_one_anion_out", s) for s in seeds for lv in B.levels()]
    tasks += [(lv, sp, SEED) for sp in B.SPLITS[1:] for lv in B.levels()]
    rows, loao = [], {}
    with ProcessPoolExecutor(workers) as ex:
        for i, ((lv, sp, s), pred) in enumerate(ex.map(_run, tasks), 1):
            r = B.evaluate(pred, sp)
            rows.append(dict(level=lv, split=sp, seed=s, MAE=r["MAE"], RMSE=r["RMSE"], R2=r["R2"], group=r["group"],
                             mean_group_MAE=r["mean_group_MAE"]))
            if sp == "leave_one_anion_out" and s == SEED:
                loao[lv] = pred
            print(f"[{i}/{len(tasks)}] {lv} {sp} seed {s}: MAE {r['MAE']:.5f}, mean per-{r['group']} "
                  f"{r['mean_group_MAE']:.5f}", flush=True)
    res = pd.DataFrame(rows)
    out = os.path.join(BENCH, "results")
    os.makedirs(out, exist_ok=True)
    res.to_csv(os.path.join(out, "reference_gb.csv"), index=False, float_format="%.5f")
    p = pd.DataFrame({"row": np.arange(len(B.points())), "fold": B._splits().leave_one_anion_out, **loao})
    p.to_csv(os.path.join(out, "gb_loao_predictions_seed42.csv"), index=False, float_format="%.6g")

    lo = res[res.split == "leave_one_anion_out"].groupby("level")
    summ = pd.DataFrame({"loao_MAE_mean": lo.MAE.mean(), "loao_MAE_sd": lo.MAE.std(),
                         "loao_mean_anion_MAE": lo.mean_group_MAE.mean(), "loao_seeds": lo.size()})
    for sp in B.SPLITS[1:]:
        summ[f"{sp}_MAE"] = res[(res.split == sp)].set_index("level").MAE
    summ.loc[B.levels()].rename_axis("level").reset_index().to_csv(
        os.path.join(out, "reference_gb_summary.csv"), index=False, float_format="%.5f")

    print("\nreproduction of the published pooled leave-one-anion-out MAE (seed by seed):")
    worst = 0.0
    for lv, (tab, name) in PUBLISHED.items():
        pub = pd.read_csv(os.path.join(PAPER, f"{tab}.csv")).query("set == @name").set_index("seed").pooled
        ours = res[(res.level == lv) & (res.split == "leave_one_anion_out")].set_index("seed").MAE
        d = (ours.loc[pub.index.intersection(ours.index)] - pub).abs().max()
        worst = max(worst, d)
        print(f"  {lv:15s} vs {tab}:{name:16s} seeds {sorted(pub.index.intersection(ours.index))}: max diff {d:.6f}")
    assert worst < 6e-6, "reference does not reproduce the published values"

    for f in ("baselines_summary.csv", "baselines_by_anion.csv"):
        src = os.path.join(PAPER, f)
        if os.path.exists(src):
            shutil.copy(src, os.path.join(out, "modern_" + f))
    return summ


def main():
    os.makedirs(BENCH, exist_ok=True)
    df, y, counts, ours = source()
    m = write_files(df, y, counts, ours)
    check_files(df, y, ours, m)
    p = B.points()
    print(f"{len(p)} points, {p.IL.nunique()} ILs, {p.cation.nunique()} cations, {p.anion.nunique()} anions, "
          f"{p.ref_doi.nunique()} publications, {p.set_id.nunique()} ILThermo sets -> {BENCH}")
    if "--skip-reference" not in sys.argv:
        print(reference(arg("--seeds", 5), arg("--workers", 7)).to_string())


if __name__ == "__main__":
    main()
