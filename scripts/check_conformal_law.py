"""Roadmap steps 5.3 + 5.4: conformal intervals around the projected Henry-law model, for new anions.

The projected Henry-law model of scripts/check_physics_law.py is the best point model so far (pooled
leave-one-anion-out MAE 0.0361 against 0.0368 for boosting, 5 seeds). Its intervals have so far been borrowed
from boosting. Here they are calibrated on the projected model itself, with the anion-grouped methods of
scripts/check_conformal.py, on the same 23 leave-one-anion-out folds and the same seed (42).

Centres (both computed here, so the two are compared on identical fits):
  boosting  gradient boosting on the Phase 5 set (settings of check_conformal.py / check_physics_law.py)
  henry     the boosting predictions for each IL projected onto the exactly-Henry law
            f = K_H(T) x exp(b x + c x^2), ln K_H = h0 + h1 tau (check_physics_law.HenryLaw, non-robust fit
            to the predictions at the asked T, P; no measured x used)

Calibration for held-out anion a uses only the other 22 anions: anion j is predicted by the model trained
without a and j (nested leave-one-anion-out), projected per IL for the henry centre. The model without
{a, j} is the same for (a, j) and (j, a), so 253 nested fits cover all pairs. Methods (definitions in
check_conformal.py): loao_rows, loao_group, jk_group (jackknife+ over anions, the nested centres on a also
projected), scaled_group (scores / (mu (1 - mu) + 0.01)), scaled_tuned (floor from 0.005-0.1 chosen on the
calibration anions only). The quantile-regression methods (cqr) have no projected counterpart and are left out.

Sanity check: the boosting rows must reproduce paper/data/conformal_overall.csv (same fits, same seed).

Output: paper/data/conformal_law_by_anion.csv   per centre, anion, method and level: coverage, width,
                                                interval score, MAE of the centre
        paper/data/conformal_law_overall.csv    per centre, method and level: coverage over anions and rows,
                                                worst anion, anions below target - 10 %, width, interval score,
                                                Spearman of width against per-anion MAE

Run from the repository root:
    python scripts/check_conformal_law.py [--workers 7] [--cache fits.pkl]
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_conformal import (LEVELS, choose_floor, group_quantile, interval_score, jackknife_plus,  # noqa: E402
                             row_quantile, scale)
from check_cosmors_feature import OUT, arg  # noqa: E402
from check_physics_law import HenryLaw, fit_law, inv_t  # noqa: E402
from check_sigma_moments_feature import phase5_cols, prepare  # noqa: E402
from check_validation import SEED  # noqa: E402
from co2_fugacity import fugacity  # noqa: E402

CENTRES = ("boosting", "henry")
METHODS = ("loao_rows", "loao_group", "jk_group", "scaled_group", "scaled_tuned")
LAW = HenryLaw()
_W = {}


def _init():
    df, y, base, _ = prepare()
    T, P = df.Temperature_K.to_numpy(), df.Pressure_kPa.to_numpy()
    _W.update(y=y, g=df.anion.to_numpy(), il=df.IL.to_numpy(), X=df[phase5_cols(base)].to_numpy(float),
              lnf=np.log(fugacity(T, P)[1] / 1000), it=inv_t(T))


def project(pred, rows):
    """The predictions at `rows` projected per IL onto the Henry law."""
    out = np.empty(len(rows))
    il, lnf, it = _W["il"][rows], _W["lnf"][rows], _W["it"][rows]
    for name in np.unique(il):
        k = il == name
        th = fit_law(LAW, np.clip(pred[k], 0, 1), lnf[k], it[k], robust=False)
        out[k] = LAW.predict(th, lnf[k], it[k])
    return out


def _fit(task):
    """("outer", a): train without a. ("pair", a, j): train without a and j. Predict the left-out anions' rows,
    raw and projected; returns {anion: (raw, projected)}."""
    X, y, g = _W["X"], _W["y"], _W["g"]
    out_anions = task[1:]
    tr = ~np.isin(g, out_anions)
    m = HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, random_state=SEED).fit(X[tr], y[tr])
    res = {}
    for b in out_anions:
        rows = np.flatnonzero(g == b)
        raw = m.predict(X[rows])
        res[b] = (raw, project(raw, rows))
    return task, res


def main():
    workers = arg("--workers", 7)
    df, y, _, _ = prepare()
    g = df.anion.to_numpy()
    anions = sorted(df.anion.unique())
    tasks = [("outer", a) for a in anions]
    tasks += [("pair", a, j) for i, a in enumerate(anions) for j in anions[i + 1:]]
    cache = sys.argv[sys.argv.index("--cache") + 1] if "--cache" in sys.argv else None
    res = pd.read_pickle(cache) if cache and os.path.exists(cache) else {}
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

    def nested(a, j):
        """Predictions (raw, projected) of anion j's rows and of a's rows by the model without a and j."""
        r = res[("pair",) + tuple(sorted((a, j)))]
        return r[j], r[a]

    rows = []
    for a in anions:
        te = g == a
        yt = y[te]
        cal = [j for j in anions if j != a]
        for ci, centre in enumerate(CENTRES):
            mu = res[("outer", a)][a][ci]
            mus = [nested(a, j)[0][ci] for j in cal]
            ys = [y[g == j] for j in cal]
            s_abs = [np.abs(yj - mj) for yj, mj in zip(ys, mus)]
            nest_a = [nested(a, j)[1][ci] for j in cal]
            for alpha in LEVELS:
                fl = choose_floor(s_abs, mus, ys, alpha)
                q = {"loao_rows": row_quantile(np.concatenate(s_abs), alpha),
                     "loao_group": group_quantile(s_abs, alpha),
                     "scaled_group": group_quantile([s / scale(m) for s, m in zip(s_abs, mus)], alpha),
                     "scaled_tuned": group_quantile([s / scale(m, fl) for s, m in zip(s_abs, mus)], alpha)}
                for m in METHODS:
                    if m == "jk_group":
                        L, U = jackknife_plus(nest_a, nest_a, s_abs, alpha)
                    elif m.startswith("scaled"):
                        f_m = fl if m == "scaled_tuned" else 0.01
                        L, U = mu - q[m] * scale(mu, f_m), mu + q[m] * scale(mu, f_m)
                    else:
                        L, U = mu - q[m], mu + q[m]
                    L, U = np.clip(L, 0, 1), np.clip(U, 0, 1)
                    rows.append(dict(centre=centre, anion=a, n_points=te.sum(), method=m, level=1 - alpha,
                                     floor=fl if m == "scaled_tuned" else np.nan,
                                     coverage=np.mean((yt >= L) & (yt <= U)), width=np.mean(U - L),
                                     interval_score=interval_score(yt, L, U, alpha).mean(),
                                     mae=np.mean(np.abs(yt - mu))))
    by = pd.DataFrame(rows)
    for ci, centre in enumerate(CENTRES):
        p = np.zeros(len(y))
        for a in anions:
            p[g == a] = res[("outer", a)][a][ci]
        print(f"{centre:8s} pooled leave-one-anion-out MAE {np.mean(np.abs(p - y)):.4f}, "
              f"mean per-anion MAE {by[(by.centre == centre) & (by.method == 'loao_group')].mae.mean():.4f}")

    def overall(d, level):
        rho, p = spearmanr(d.width, d.mae)
        return dict(coverage_anion_mean=d.coverage.mean(), coverage_rows=np.average(d.coverage, weights=d.n_points),
                    coverage_worst=d.coverage.min(), worst_anion=d.anion.iloc[d.coverage.argmin()],
                    n_below_target_minus_10=int((d.coverage < level - 0.10).sum()),
                    width_anion_mean=d.width.mean(), width_rows=np.average(d.width, weights=d.n_points),
                    interval_score_anion_mean=d.interval_score.mean(), spearman_width_mae=rho, spearman_p=p)
    ov = pd.DataFrame([dict(centre=c, level=lv, method=m, **overall(d, lv))
                       for (c, lv, m), d in by.groupby(["centre", "level", "method"], sort=False)])
    os.makedirs(OUT, exist_ok=True)
    by.to_csv(os.path.join(OUT, "conformal_law_by_anion.csv"), index=False, float_format="%.4f")
    ov.to_csv(os.path.join(OUT, "conformal_law_overall.csv"), index=False, float_format="%.4f")
    with pd.option_context("display.width", 220):
        print(ov.round(3).to_string(index=False))
        w = by[by.level == 0.9].pivot_table(index="anion", columns=["method", "centre"], values="coverage")
        print(w[[(m, c) for m in ("loao_group", "scaled_tuned") for c in CENTRES]].round(2).to_string())


if __name__ == "__main__":
    main()
