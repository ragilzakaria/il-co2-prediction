"""Roadmap step 5.3: do the model's own error bars hold for new anions? Gaussian-process and ensemble error bars
against the conformal intervals of scripts/check_conformal.py, on the same leave-one-anion-out folds (23 anions,
Phase 5 feature set, curated data). No calibration on held-out anions anywhere.

Methods (interval for every point of the held-out anion, 90 % and 80 %):
  gp_logit   Gaussian process on logit x(CO2) (x clipped to 0.001-0.999): Matern 5/2 kernel with one length scale
             per input, plus white noise, hyperparameters by maximum likelihood. Inputs: 1000/T and ln P, and the
             first N_PC principal components of the 40 standardised ion descriptors (PCA on the training rows).
             Trained on at most N_PER_IL random rows per IL (an exact GP on 12,000 rows is too slow), predicted on
             every held-out row; the interval mu +- z sd on the logit scale, mapped back to x (so it narrows near
             0 and 1 like the spread of a mole fraction).
  ens_sd     20 gradient-boosting models (settings of check_conformal.py), each trained on a bootstrap sample of
             the training ILs (whole ILs drawn with replacement); interval mean +- z SD of the 20 predictions.
             The usual "ensemble error bar": only the disagreement between members.
  ens_oob    the same centre with variance SD^2 + s^2, where s^2 is the mean squared error of every member on
             the ILs left out of its bootstrap sample (out-of-bag ILs: an honest new-IL error, but pooled over
             all ILs, so constant width apart from the SD).
Conformal methods for comparison are read from paper/data/conformal_by_anion.csv (loao_group, cqr_group, jk_group,
scaled_tuned; same folds, same target).

Reported per anion and level: coverage, mean width, interval (Winkler) score, MAE of the centre. Overall: coverage
averaged over anions and over rows, worst anion, anions below target - 10 %, width, interval score; and whether
the error bar flags the bad anions: Spearman rank correlation over anions between mean width and MAE (with p),
and over rows between half-width and absolute error.

Output: paper/data/gp_uncertainty_by_anion.csv, paper/data/gp_uncertainty_overall.csv

Run from the repository root:
    python scripts/check_gp_uncertainty.py [--workers 7] [--per-il 15] [--only "[NfO],[PF6]"] [--cache fits.pkl]
--per-il other than 15 writes files with the suffix _perIL<n> (a check that the GP subsample is large enough).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from scipy.special import expit, logit
from scipy.stats import norm, spearmanr
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_conformal import interval_score  # noqa: E402
from check_cosmors_feature import OUT, arg  # noqa: E402
from check_sigma_moments_feature import phase5_cols, prepare  # noqa: E402
from check_validation import SEED  # noqa: E402

LEVELS = (0.10, 0.20)
N_PER_IL = 15  # --per-il
N_PC = 8
N_ENS = 20
CONFORMAL = ("loao_group", "cqr_group", "jk_group", "scaled_tuned")
_W = {}


def _init(per_il=N_PER_IL):
    global N_PER_IL
    N_PER_IL = per_il
    df, y, base, _ = prepare()
    X = df[phase5_cols(base)].to_numpy(float)
    assert phase5_cols(base)[:2] == ["Temperature_K", "Pressure_kPa"]
    _W.update(y=y, g=df.anion.to_numpy(), il=df.IL.to_numpy(), X=X,
              TP=np.column_stack([1000 / X[:, 0], np.log(X[:, 1])]), D=X[:, 2:])


def fit_gp(a):
    y, g, il, TP, D = _W["y"], _W["g"], _W["il"], _W["TP"], _W["D"]
    rng = np.random.default_rng(SEED)
    tr = np.flatnonzero(g != a)
    keep = np.concatenate([rng.permutation(tr[il[tr] == i])[:N_PER_IL] for i in np.unique(il[tr])])
    dm, ds = D[keep].mean(0), D[keep].std(0)
    ds[ds == 0] = 1
    pca = PCA(N_PC, random_state=SEED).fit((D[keep] - dm) / ds)
    tm, ts = TP[keep].mean(0), TP[keep].std(0)
    pc_scale = np.sqrt(pca.explained_variance_[0])

    def feats(idx):
        return np.column_stack([(TP[idx] - tm) / ts, pca.transform((D[idx] - dm) / ds) / pc_scale])

    t = logit(np.clip(y, 1e-3, 1 - 1e-3))
    kern = (ConstantKernel(1.0) * Matern(length_scale=np.ones(2 + N_PC), length_scale_bounds=(1e-2, 1e3), nu=2.5)
            + WhiteKernel(0.05, (1e-5, 10)))
    m = GaussianProcessRegressor(kern, normalize_y=True, random_state=SEED).fit(feats(keep), t[keep])
    te = np.flatnonzero(g == a)
    mu, sd = m.predict(feats(te), return_std=True)
    return dict(mu=mu, sd=sd, n_train=len(keep), pca_var=pca.explained_variance_ratio_.sum(), kernel=str(m.kernel_))


def fit_member(a, k):
    X, y, g, il = _W["X"], _W["y"], _W["g"], _W["il"]
    rng = np.random.default_rng([SEED, k])
    ils = np.unique(il[g != a])
    draw = rng.choice(ils, len(ils), replace=True)
    rows = np.concatenate([np.flatnonzero(il == i) for i in draw])
    oob = np.flatnonzero((g != a) & ~np.isin(il, draw))
    m = HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, random_state=SEED + k).fit(X[rows], y[rows])
    return dict(pred=m.predict(X[g == a]), oob_sq=np.mean((y[oob] - m.predict(X[oob])) ** 2), n_oob=len(oob))


def _fit(task):
    return task, (fit_gp(task[1]) if task[0] == "gp" else fit_member(task[1], task[2]))


def main():
    workers = arg("--workers", 7)
    per_il = arg("--per-il", N_PER_IL)
    df, y, _, _ = prepare()
    g = df.anion.to_numpy()
    anions = sorted(df.anion.unique())
    only = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else anions
    tasks = [("gp", a, 0) for a in only] + [("ens", a, k) for a in only for k in range(N_ENS)]
    cache = sys.argv[sys.argv.index("--cache") + 1] if "--cache" in sys.argv else None
    res = pd.read_pickle(cache) if cache and os.path.exists(cache) else {}
    todo = [t for t in tasks if t not in res]
    t0 = time.time()
    if todo:
        with ProcessPoolExecutor(workers, initializer=_init, initargs=(per_il,)) as ex:
            futs = [ex.submit(_fit, t) for t in sorted(todo, key=lambda t: t[0] != "gp")]  # slow GP fits first
            for n, f in enumerate(as_completed(futs), 1):
                task, out = f.result()
                res[task] = out
                if task[0] == "gp" or n % 50 == 0 or n == len(todo):
                    print(f"[{time.time() - t0:5.0f}s] {n}/{len(todo)} fits ({task[0]} {task[1]})", flush=True)
        if cache:
            pd.to_pickle(res, cache)

    rows, flags = [], []
    for a in only:
        te = g == a
        yt = y[te]
        gp = res[("gp", a, 0)]
        P = np.column_stack([res[("ens", a, k)]["pred"] for k in range(N_ENS)])
        e_mu, e_sd = P.mean(1), P.std(1, ddof=1)
        s2 = np.mean([res[("ens", a, k)]["oob_sq"] for k in range(N_ENS)])
        centre = {"gp_logit": expit(gp["mu"]), "ens_sd": e_mu, "ens_oob": e_mu}
        for alpha in LEVELS:
            z = norm.ppf(1 - alpha / 2)
            bands = {"gp_logit": (expit(gp["mu"] - z * gp["sd"]), expit(gp["mu"] + z * gp["sd"])),
                     "ens_sd": (e_mu - z * e_sd, e_mu + z * e_sd),
                     "ens_oob": (e_mu - z * np.sqrt(e_sd ** 2 + s2), e_mu + z * np.sqrt(e_sd ** 2 + s2))}
            for m, (L, U) in bands.items():
                L, U = np.clip(L, 0, 1), np.clip(U, 0, 1)
                rows.append(dict(anion=a, n_points=te.sum(), method=m, level=1 - alpha,
                                 coverage=np.mean((yt >= L) & (yt <= U)), width=np.mean(U - L),
                                 interval_score=interval_score(yt, L, U, alpha).mean(),
                                 mae=np.mean(np.abs(yt - centre[m]))))
                if alpha == 0.10:
                    flags.append(pd.DataFrame({"anion": a, "method": m, "half": (U - L) / 2,
                                               "abs_err": np.abs(yt - centre[m])}))
        print(f"{a:12s} n {te.sum():5d}  GP MAE {np.mean(np.abs(yt - centre['gp_logit'])):.4f} "
              f"(train {gp['n_train']}, PCA {gp['pca_var']:.2f})  ens MAE {np.mean(np.abs(yt - e_mu)):.4f}  "
              f"ens SD {e_sd.mean():.4f}  OOB s {np.sqrt(s2):.4f}", flush=True)
    by = pd.DataFrame(rows)
    conf_path = os.path.join(OUT, "conformal_by_anion.csv")
    if os.path.exists(conf_path):
        c = pd.read_csv(conf_path)
        c = c[c.method.isin(CONFORMAL) & c.anion.isin(only)]
        by = pd.concat([by, c[by.columns]], ignore_index=True)
    fl = pd.concat(flags)

    out = []
    for (lv, m), d in by.groupby(["level", "method"], sort=False):
        r = dict(level=lv, method=m, coverage_anion_mean=d.coverage.mean(),
                 coverage_rows=np.average(d.coverage, weights=d.n_points), coverage_worst=d.coverage.min(),
                 worst_anion=d.anion.iloc[d.coverage.argmin()], n_below_target_minus_10=int((d.coverage < lv - 0.1).sum()),
                 width_anion_mean=d.width.mean(), interval_score_anion_mean=d.interval_score.mean(),
                 mae_anion_mean=d.mae.mean())
        rho, p = spearmanr(d.width, d.mae)
        r.update(spearman_width_mae_anions=rho, p_width_mae=p)
        f = fl[fl.method == m]
        if len(f):
            r["spearman_halfwidth_abserr_rows"] = spearmanr(f.half, f.abs_err)[0]
        out.append(r)
    ov = pd.DataFrame(out)
    suffix = ("" if only == anions else "_partial") + ("" if per_il == 15 else f"_perIL{per_il}")
    by.to_csv(os.path.join(OUT, f"gp_uncertainty_by_anion{suffix}.csv"), index=False, float_format="%.4f")
    ov.to_csv(os.path.join(OUT, f"gp_uncertainty_overall{suffix}.csv"), index=False, float_format="%.4f")
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(ov.round(3).to_string(index=False))
        print(by[by.level == 0.9].pivot(index="anion", columns="method", values="coverage").round(2).to_string())
    print("GP kernels (first fold):", res[("gp", only[0], 0)]["kernel"])


if __name__ == "__main__":
    main()
