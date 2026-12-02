"""Prediction intervals for new anions: does conformal calibration hold under leave-one-anion-out shift?

Model: gradient boosting on the Phase 5 feature set (σ-moments + ln K_H + wB97X-D3 + counts, as
scripts/check_seed_spread.py "wb97xd3_KH_sig"; check_sigma_moments_feature.phase5_cols), curated dataset, leave-one-anion-out (23 folds).

For every held-out anion a, the interval for its points comes from calibration scores computed only
on the other 22 anions, in one of these ways:

  naive_rows   absolute residuals from 5-fold cross-validation over random rows of the 22 anions
               (the usual split-conformal recipe; it ignores that a test point comes from a new anion)
  loao_rows    absolute residuals from leave-one-anion-out inside the 22 anions (nested: anion j is
               predicted by a model trained without a and j), every row weighted equally
  loao_group   the same residuals, every anion weighted equally (each of the G = 22 calibration anions
               gets weight 1/(G+1), spread over its points; the remaining 1/(G+1) sits at +inf). This is
               the pooled-CDF method for groups of Dunn, Wasserman and Ramdas (JASA 2023), with
               the anion as the exchangeable unit.
  cqr_group    conformalised quantile regression (Romano, Patterson and Candès, NeurIPS 2019): gradient
               boosting for the 5 % and 95 % quantiles, scores max(lo - y, y - hi) from the same nested
               leave-one-anion-out, anion-weighted as loao_group.
  jk_group     jackknife+ over anions (Barber, Candès, Ramdas and Tibshirani, Ann. Stat. 2021), anion-
               weighted: the upper end is the weighted (1 - alpha) quantile of mu_-j(x) + |r_j| over all
               calibration points of all anions j, the lower end the alpha quantile of mu_-j(x) - |r_j|,
               where mu_-j is the nested model trained without a and j and r_j its residuals on j. When
               the 22 nested models disagree about x (the prediction leans on particular training
               anions), the interval widens; this is the anion-adaptive method.
  jk_cqr_group the same with the nested quantile models and CQR scores: upper = quantile of
               hi_-j(x) + E_j, lower = quantile of lo_-j(x) - E_j.
  scaled_group normalised scores |y - mu| / s(mu) with s(mu) = mu (1 - mu) + 0.01 (mu clipped to
               [0, 1]), from the nested leave-one-anion-out, anion-weighted as loao_group; interval
               mu +- q s(mu). The scale is the binomial-like spread of a mole fraction: the leave-one-
               anion-out error divided by mu (1 - mu) is nearly constant (0.20-0.29) across predicted
               x(CO2) from 0.02 to 0.8, while the error itself grows eightfold. No fitted parameters
               (the form was chosen after looking at the first-run residuals; 0.01 keeps s > 0).
  scaled_tuned the same with the floor (0.01 above) chosen from 0.005-0.1 by an inner leave-one-
               anion-out over the 22 calibration anions only (lowest interval score averaged over
               anions); the held-out anion is never used.

Every interval is also rated with the interval (Winkler) score, width + 2/alpha x miss distance
(Gneiting and Raftery, JASA 2007), lower is better, averaged per anion.

The interval centre (or the quantile pair for cqr_group) of the first four comes from the model
trained on all 22 anions. Intervals are clipped to [0, 1] (x(CO2) is a mole fraction). Target coverage 90 % and 80 %.

Output: paper/data/conformal_by_anion.csv   per anion, method and level: coverage, mean width
        paper/data/conformal_overall.csv    per method and level: coverage averaged over anions and
                                            over rows, worst anion, anions below target - 10 %, width
        paper/data/conformal_predictions.csv  per row: outer prediction and quantiles, and jk_sd, the
                                            spread (SD) of the 22 nested predictions

Run from the repository root (fits spread over --workers processes, one thread each):
    python scripts/check_conformal.py [--workers 7] [--only "[HSO4],[TOS]"] [--cache fits.pkl]
--cache keeps the fitted predictions in a pickle (about 15 MB) and reuses them on the next run.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import KFold

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_cosmors_feature import OUT, arg  # noqa: E402
from check_sigma_moments_feature import phase5_cols, prepare  # noqa: E402
from check_validation import SEED  # noqa: E402

LEVELS = (0.10, 0.20)        # miscoverage alpha
Q_LO, Q_HI = 0.05, 0.95      # quantile models for cqr_group
METHODS = ("naive_rows", "loao_rows", "loao_group", "cqr_group", "jk_group", "jk_cqr_group", "scaled_group",
           "scaled_tuned")
FLOORS = (0.005, 0.01, 0.02, 0.03, 0.05, 0.1)   # candidate floors for scaled_tuned
_W = {}


def scale(mu, floor=0.01):
    m = np.clip(mu, 0, 1)
    return m * (1 - m) + floor


def interval_score(yv, L, U, alpha):
    """Interval (Winkler) score of Gneiting and Raftery (JASA 2007): width plus 2/alpha times the miss."""
    return (U - L) + 2 / alpha * (np.maximum(L - yv, 0) + np.maximum(yv - U, 0))


def choose_floor(s_abs, mus, ys, alpha):
    """Floor of scaled_tuned, picked with the calibration anions only: leave one calibration anion out,
    calibrate on the other 21, score the left-out anion's intervals; lowest interval score averaged over
    anions wins."""
    best = None
    for fl in FLOORS:
        sc = [s / scale(m, fl) for s, m in zip(s_abs, mus)]
        tot = 0.0
        for k in range(len(sc)):
            q = group_quantile(sc[:k] + sc[k + 1:], alpha)
            L = np.clip(mus[k] - q * scale(mus[k], fl), 0, 1)
            U = np.clip(mus[k] + q * scale(mus[k], fl), 0, 1)
            tot += interval_score(ys[k], L, U, alpha).mean()
        if best is None or tot < best[1]:
            best = (fl, tot)
    return best[0]


def model(kind):
    kw = dict(max_iter=500, learning_rate=0.05, random_state=SEED)
    if kind == "mean":
        return HistGradientBoostingRegressor(**kw)
    return HistGradientBoostingRegressor(loss="quantile", quantile=Q_LO if kind == "lo" else Q_HI, **kw)


def _init():
    df, y, base, _ = prepare()
    _W.update(y=y, g=df.anion.to_numpy(), X=df[phase5_cols(base)].to_numpy(float))


def _fit(task):
    """("outer", a, None): train without a, predict a. ("inner", a, j): train without a and j, predict j
    (keys mean, lo, hi) and a (keys mean_a, lo_a, hi_a). ("naive", a, None): 5-fold random-row CV over
    the rows without a, absolute residuals."""
    kind, a, j = task
    X, y, g = _W["X"], _W["y"], _W["g"]
    if kind == "naive":
        idx = np.flatnonzero(g != a)
        res = np.empty(len(idx))
        for tr, te in KFold(5, shuffle=True, random_state=SEED).split(idx):
            m = model("mean").fit(X[idx[tr]], y[idx[tr]])
            res[te] = np.abs(y[idx[te]] - m.predict(X[idx[te]]))
        return task, {"abs": res}
    tr = (g != a) if kind == "outer" else (g != a) & (g != j)
    te = g == (a if kind == "outer" else j)
    out = {}
    for k in ("mean", "lo", "hi"):
        m = model(k).fit(X[tr], y[tr])
        out[k] = m.predict(X[te])
        if kind == "inner":
            out[k + "_a"] = m.predict(X[g == a])
    return task, out


def row_quantile(s, alpha):
    """Split-conformal quantile, every score weighted equally."""
    s = np.sort(s)
    k = int(np.ceil((1 - alpha) * (len(s) + 1)))
    return np.inf if k > len(s) else s[k - 1]


def group_quantile(scores, alpha):
    """Pooled-CDF quantile with every group weighted 1/(G+1) and 1/(G+1) at +inf."""
    G = len(scores)
    s = np.concatenate(scores)
    w = np.concatenate([np.full(len(x), 1.0 / (len(x) * (G + 1))) for x in scores])
    o = np.argsort(s)
    cw = np.cumsum(w[o])
    hit = np.flatnonzero(cw >= 1 - alpha - 1e-12)
    return np.inf if len(hit) == 0 else s[o][hit[0]]


def jackknife_plus(c_lo, c_hi, scores, alpha, chunk=256):
    """Anion-weighted jackknife+ bounds for the test rows.

    c_lo, c_hi: per calibration anion j, the nested model's lower and upper centre at every test row
    (arrays of length n_test); scores: per j, its calibration scores. Every anion carries weight
    1/(G+1) spread over its points, 1/(G+1) sits at infinity."""
    G = len(scores)
    w = np.concatenate([np.full(len(s), 1.0 / (len(s) * (G + 1))) for s in scores])
    S = np.concatenate(scores)
    rep = np.concatenate([np.full(len(s), k) for k, s in enumerate(scores)])
    Clo, Chi = np.column_stack(c_lo), np.column_stack(c_hi)      # n_test x G, expanded per chunk

    def upper(V):                       # weighted (1 - alpha) quantile of each row
        o = np.argsort(V, axis=1)
        cw = np.cumsum(w[o], axis=1)
        k = (cw < 1 - alpha - 1e-12).sum(1)
        out = np.full(len(V), np.inf)
        ok = k < V.shape[1]
        out[ok] = np.take_along_axis(V, o, 1)[ok, k[ok]]
        return out

    lo, hi = np.empty(len(Clo)), np.empty(len(Clo))
    for i in range(0, len(Clo), chunk):
        sl = slice(i, i + chunk)
        hi[sl] = upper(Chi[sl][:, rep] + S)
        lo[sl] = -upper(-(Clo[sl][:, rep] - S))
    return lo, hi


def main():
    workers = arg("--workers", 7)
    df, y, _, _ = prepare()
    g = df.anion.to_numpy()
    anions = sorted(df.anion.unique())
    only = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else anions
    assert set(only) <= set(anions), f"unknown anions {set(only) - set(anions)}"

    tasks = [(k, a, None) for a in only for k in ("outer", "naive")]
    tasks += [("inner", a, j) for a in only for j in anions if j != a]
    cache = sys.argv[sys.argv.index("--cache") + 1] if "--cache" in sys.argv else None
    res = {}
    if cache and os.path.exists(cache):
        res = pd.read_pickle(cache)
        print(f"fits read from {cache}")
    todo = [t for t in tasks if t not in res]
    t0 = time.time()
    if todo:
        with ProcessPoolExecutor(workers, initializer=_init) as ex:
            futs = [ex.submit(_fit, t) for t in todo]
            for n, f in enumerate(as_completed(futs), 1):
                task, out = f.result()
                res[task] = out
                if n % 25 == 0 or n == len(todo):
                    print(f"[{time.time() - t0:5.0f}s] {n}/{len(todo)} fits", flush=True)
        if cache:
            pd.to_pickle(res, cache)

    rows, preds = [], []
    for a in only:
        te = g == a
        yt, o = y[te], res[("outer", a, None)]
        mu, lo, hi = o["mean"], o["lo"], o["hi"]
        cal = [j for j in anions if j != a]
        s_abs = [np.abs(y[g == j] - res[("inner", a, j)]["mean"]) for j in cal]
        s_cqr = [np.maximum(res[("inner", a, j)]["lo"] - y[g == j], y[g == j] - res[("inner", a, j)]["hi"])
                 for j in cal]
        s_scaled = [s / scale(res[("inner", a, j)]["mean"]) for s, j in zip(s_abs, cal)]
        nest = {k: [res[("inner", a, j)][k + "_a"] for j in cal] for k in ("mean", "lo", "hi")}
        preds.append(pd.DataFrame({"row": np.flatnonzero(te), "anion": a, "y": yt, "pred": mu,
                                   "q05": lo, "q95": hi, "jk_sd": np.column_stack(nest["mean"]).std(1)}))
        for alpha in LEVELS:
            jk = {"jk_group": jackknife_plus(nest["mean"], nest["mean"], s_abs, alpha),
                  "jk_cqr_group": jackknife_plus(nest["lo"], nest["hi"], s_cqr, alpha)}
            q = {"naive_rows": row_quantile(res[("naive", a, None)]["abs"], alpha),
                 "loao_rows": row_quantile(np.concatenate(s_abs), alpha),
                 "loao_group": group_quantile(s_abs, alpha),
                 "cqr_group": group_quantile(s_cqr, alpha),
                 "scaled_group": group_quantile(s_scaled, alpha)}
            mus = [res[("inner", a, j)]["mean"] for j in cal]
            fl = choose_floor(s_abs, mus, [y[g == j] for j in cal], alpha)
            q["scaled_tuned"] = group_quantile([s / scale(m, fl) for s, m in zip(s_abs, mus)], alpha)
            for m in METHODS:
                if m in jk:
                    L, U = jk[m]
                    q[m] = np.nan
                elif m in ("scaled_group", "scaled_tuned"):
                    f_m = fl if m == "scaled_tuned" else 0.01
                    L, U = mu - q[m] * scale(mu, f_m), mu + q[m] * scale(mu, f_m)
                else:
                    L, U = (lo - q[m], hi + q[m]) if m == "cqr_group" else (mu - q[m], mu + q[m])
                L, U = np.clip(L, 0, 1), np.clip(U, 0, 1)
                rows.append(dict(anion=a, n_points=te.sum(), method=m, level=1 - alpha, q=q[m],
                                 floor=fl if m == "scaled_tuned" else np.nan,
                                 coverage=np.mean((yt >= L) & (yt <= U)), width=np.mean(U - L),
                                 interval_score=interval_score(yt, L, U, alpha).mean(),
                                 mae=np.mean(np.abs(yt - mu))))
    by = pd.DataFrame(rows)
    pr = pd.concat(preds).sort_values("row")
    print(f"pooled leave-one-anion-out MAE of the centre model: {np.mean(np.abs(pr.y - pr.pred)):.4f}")

    def overall(level, method, d):
        tgt = level
        return dict(level=level, method=method, **{"coverage_anion_mean": d.coverage.mean(),
                          "coverage_rows": np.average(d.coverage, weights=d.n_points),
                          "coverage_worst": d.coverage.min(),
                          "worst_anion": d.anion.iloc[d.coverage.argmin()],
                          "n_below_target_minus_10": int((d.coverage < tgt - 0.10).sum()),
                          "width_anion_mean": d.width.mean(),
                          "width_rows": np.average(d.width, weights=d.n_points),
                          "interval_score_anion_mean": d.interval_score.mean()})
    ov = pd.DataFrame([overall(lv, m, d) for (lv, m), d in by.groupby(["level", "method"], sort=False)])

    suffix = "" if only == anions else "_partial"
    os.makedirs(OUT, exist_ok=True)
    by.to_csv(os.path.join(OUT, f"conformal_by_anion{suffix}.csv"), index=False, float_format="%.4f")
    ov.to_csv(os.path.join(OUT, f"conformal_overall{suffix}.csv"), index=False, float_format="%.4f")
    pr.to_csv(os.path.join(OUT, f"conformal_predictions{suffix}.csv"), index=False, float_format="%.5f")
    with pd.option_context("display.width", 200):
        print(ov.round(3).to_string(index=False))
        print(by[by.level == 0.9].pivot(index="anion", columns="method", values="coverage")[list(METHODS)]
              .join(by[(by.level == 0.9) & (by.method == "loao_group")].set_index("anion")[["n_points", "mae"]])
              .round(3).to_string())


if __name__ == "__main__":
    main()
