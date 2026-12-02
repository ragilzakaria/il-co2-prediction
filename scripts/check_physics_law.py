"""Roadmap step 5.4: a physics-shaped model, so x(CO2) rises with pressure and falls with temperature by
construction.

Two solubility laws per ionic liquid (f: fugacity of pure CO2 in MPa, Peng-Robinson,
scripts/co2_fugacity.py; tau = 1000 (1/298.15 - 1/T)):

  logit   logit x = alpha ln f - h0 - h1 tau,   alpha > 0, h1 > 0   (3 parameters)
          x lies in (0, 1) and rises with f by construction. Henry's law only when alpha = 1, so its
          Henry constant (taken as f / x at f = 0.1 MPa) depends on the high-pressure shape.
  henry   f = K_H(T) x exp(b x + c x^2),   ln K_H = h0 + h1 tau,   h1 > 0   (4 parameters)
          exactly Henry's law as x -> 0 (K_H(298.15 K) = exp(h0) in MPa), with a two-term
          non-ideality for larger x; solved for x by Newton steps in ln x. f rising with x on
          0 <= x <= 0.95 (1 + b x + 2 c x^2 > 0) is enforced with a penalty in every fit, so x rises with f.
Both: h1 is a van 't Hoff term, Delta H_sol = -R h1 kJ/mol (h1 = 1.88 is -15.6 kJ/mol).

1. Law check: each law fitted to each IL (and to each data set) on its own; Henry constants at the
   Palomar et al. 2011 temperatures against their experimental values (17 of their 18 ILs are in our
   data; data/literature_reference/raw/palomar2011_cosmors.csv).
2. Projection: leave-one-anion-out gradient boosting (the Phase 5 set: σ-moments + ln K_H + wB97X-D3 + counts, seeds 42, 1-4);
   for every IL of the held-out anion the law is fitted to the boosting predictions at the conditions
   asked for (its T, P points; no measured x is used). The result is the law's prediction. For the
   henry law, the projected K_H of the Palomar ILs is a prediction for an anion the model never saw.
3. Law boosting (seed 42, logit law): the three parameters as functions of the IL descriptors, learned end to end
   on the x error (Newton steps per IL, a multi-output tree on the IL descriptors per round, 300
   rounds, step 0.1, depth 3, ridge 1).
Physics check of 2 (seed 42): the pressure and temperature curves of scripts/check_monotonic.py.

Output: paper/data/physics_law_fits.csv       per IL and law: parameters, Delta H, K_H(298 K), fit MAE
        paper/data/physics_law_palomar.csv    Henry constants against Palomar et al. 2011 (fitted to
                                              the data, and projected from leave-one-anion-out boosting)
        paper/data/physics_law_seeds.csv      pooled MAE per method and seed
        paper/data/physics_law_by_anion.csv   per anion MAE (seed mean) per method
        paper/data/physics_law_violations.csv curves breaking the P or T trend, boosting vs projected

Run from the repository root:
    python scripts/check_physics_law.py [--seeds 5] [--workers 7]
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import expit
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.tree import DecisionTreeRegressor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_cosmors_feature import OUT, ROOT, arg  # noqa: E402
from check_monotonic import TOL, curves, violates  # noqa: E402
from check_sigma_moments_feature import phase5_cols, prepare  # noqa: E402
from check_validation import SEED  # noqa: E402
from co2_fugacity import fugacity  # noqa: E402

PALOMAR = os.path.join(ROOT, "data", "literature_reference", "raw", "palomar2011_cosmors.csv")
R = 8.314462618
_W = {}
XS = np.linspace(0, 0.95, 40)


def inv_t(T):
    return 1000 * (1 / 298.15 - 1 / np.asarray(T, float))


class LogitLaw:
    name = "logit"
    prior = np.array([np.log(1.14), 1.38, np.log(1.88)])   # median per-IL fit: ln alpha, h0, ln h1

    def predict(self, th, lnf, it):
        return expit(np.exp(th[0]) * lnf - th[1] - np.exp(th[2]) * it)

    def penalty(self, th):
        return []

    def henry(self, th, T, f_mpa=0.1):
        return f_mpa / self.predict(th, np.log(f_mpa), inv_t(T))

    def describe(self, th):
        return dict(alpha=np.exp(th[0]), h0=th[1], h1=np.exp(th[2]), b=np.nan, c=np.nan)


class HenryLaw:
    name = "henry"
    prior = np.array([1.5, np.log(1.7), 0.15, 0.0])      # h0 = ln K_H(298 K), ln h1, b, c

    def predict(self, th, lnf, it):
        h0, h1, b, c = th[0], np.exp(th[1]), th[2], th[3]
        rhs = lnf - h0 - h1 * it                          # ln x + b x + c x^2 = rhs
        u = np.minimum(rhs, np.log(0.9))
        for _ in range(40):
            x = np.exp(u)
            G = u + b * x + c * x * x - rhs
            dG = np.maximum(1 + b * x + 2 * c * x * x, 0.05)
            u = np.minimum(u - G / dG, np.log(0.999))
        return np.exp(u)

    def penalty(self, th):
        return [10 * max(0.0, 0.05 - (1 + th[2] * XS + 2 * th[3] * XS ** 2).min())]

    def henry(self, th, T):
        return np.exp(th[0] + np.exp(th[1]) * inv_t(T))

    def describe(self, th):
        return dict(alpha=np.nan, h0=th[0], h1=np.exp(th[1]), b=th[2], c=th[3])


LAWS = (LogitLaw(), HenryLaw())


def fit_law(lw, target, lnf, it, robust=True, prior_weight=0.01):
    """Least-squares fit of the law's parameters; a weak pull towards its prior keeps ILs measured at
    one temperature (or only at low x) well defined."""
    r = least_squares(lambda th: np.r_[lw.predict(th, lnf, it) - target, prior_weight * (th - lw.prior),
                                       lw.penalty(th)],
                      lw.prior.copy(), loss="soft_l1" if robust else "linear", f_scale=0.02)
    return r.x


def _init():
    df, y, base, _ = prepare()
    cols = phase5_cols(base)
    _W.update(df=df, y=y, X=df[cols].to_numpy(float), g=df.anion.to_numpy())


def _gb(task):
    seed, a = task
    X, y, g = _W["X"], _W["y"], _W["g"]
    m = HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, random_state=seed).fit(X[g != a], y[g != a])
    return task, m.predict(X[g == a])


def boost_law(F, ilidx, lnf, it, y, train_il, n_il, rng, rounds=300, nu=0.1, depth=3, lam=1.0):
    rows = np.flatnonzero(np.isin(ilidx, train_il))
    TH = np.tile(LogitLaw.prior, (n_il, 1)).astype(float)
    for _ in range(rounds):
        th = TH[ilidx[rows]]
        a, h1 = np.exp(th[:, 0]), np.exp(th[:, 2])
        p = expit(a * lnf[rows] - th[:, 1] - h1 * it[rows])
        s = p * (1 - p)
        J = np.column_stack([a * lnf[rows], -np.ones(len(rows)), -h1 * it[rows]]) * s[:, None]
        G, H = np.zeros((n_il, 3)), np.zeros((n_il, 3, 3))
        np.add.at(G, ilidx[rows], (p - y[rows])[:, None] * J)
        np.add.at(H, ilidx[rows], J[:, :, None] * J[:, None, :])
        sub = rng.choice(train_il, int(0.8 * len(train_il)), replace=False)
        D = np.array([-np.linalg.solve(H[i] + lam * np.eye(3), G[i]) for i in sub])
        t = DecisionTreeRegressor(max_depth=depth, min_samples_leaf=3, max_features=0.5,
                                  random_state=int(rng.integers(1e9)))
        t.fit(F[sub], D, sample_weight=np.array([np.trace(H[i]) for i in sub]))
        TH = TH + nu * t.predict(F)
    return TH


def main():
    n_seeds, workers = arg("--seeds", 5), arg("--workers", 7)
    seeds = [SEED] + list(range(1, n_seeds))
    df, y, base, _ = prepare()
    cols = phase5_cols(base)
    T, P = df.Temperature_K.to_numpy(), df.Pressure_kPa.to_numpy()
    lnf, it = np.log(fugacity(T, P)[1] / 1000), inv_t(T)
    il_rows = df.groupby("IL").indices
    names = sorted(il_rows)
    os.makedirs(OUT, exist_ok=True)

    # 1. law check
    pal = pd.read_csv(PALOMAR).dropna(subset=["KH_CO2_exp_MPa"])
    pal = pal[[(c, a) in set(zip(df.cation, df.anion)) for c, a in zip(pal.cation, pal.anion)]]
    il_of = {(c, a): il for il, c, a in df.groupby("IL")[["cation", "anion"]].first().itertuples()}
    fits, pal_rows = [], []
    for lw in LAWS:
        err_il, err_set = np.zeros(len(y)), np.zeros(len(y))
        th_il = {}
        for il in names:
            idx = il_rows[il]
            th = th_il[il] = fit_law(lw, y[idx], lnf[idx], it[idx])
            err_il[idx] = np.abs(lw.predict(th, lnf[idx], it[idx]) - y[idx])
            d = lw.describe(th)
            fits.append(dict(law=lw.name, IL=il, anion=df.anion.iloc[idx[0]], cation=df.cation.iloc[idx[0]],
                             n_points=len(idx), n_sets=df.set_id.iloc[idx].nunique(), T_min=T[idx].min(),
                             T_max=T[idx].max(), **d, dH_kJ_mol=-R * d["h1"], KH_298_MPa=lw.henry(th, 298.15),
                             fit_MAE=err_il[idx].mean()))
        for _, idx in df.groupby("set_id").indices.items():
            th = fit_law(lw, y[idx], lnf[idx], it[idx])
            err_set[idx] = np.abs(lw.predict(th, lnf[idx], it[idx]) - y[idx])
        f_l = pd.DataFrame([r for r in fits if r["law"] == lw.name])
        wide_T = f_l[f_l.T_max - f_l.T_min >= 20]
        print(f"[{lw.name}] fitted per IL: MAE {err_il.mean():.4f} (median {np.median(err_il):.4f}); per data set "
              f"{err_set.mean():.4f}; Delta H median {wide_T.dH_kJ_mol.median():.1f} kJ/mol (IQR "
              f"{wide_T.dH_kJ_mol.quantile(.25):.1f} to {wide_T.dH_kJ_mol.quantile(.75):.1f}, {len(wide_T)} ILs over >= 20 K)")
        for r in pal.itertuples():
            pal_rows.append(dict(law=lw.name, source="fit_to_data", cation=r.cation, anion=r.anion, T_K=r.T_K,
                                 KH_exp_MPa=r.KH_CO2_exp_MPa, KH_MPa=lw.henry(th_il[il_of[(r.cation, r.anion)]], r.T_K)))
    pd.DataFrame(fits).to_csv(os.path.join(OUT, "physics_law_fits.csv"), index=False, float_format="%.4f")

    # 2. boosting predictions, then projection onto each law
    anions = sorted(df.anion.unique())
    g = df.anion.to_numpy()
    t0, oof = time.time(), {s: np.zeros(len(y)) for s in seeds}
    with ProcessPoolExecutor(workers, initializer=_init) as ex:
        for (s, a), p in ex.map(_gb, [(s, a) for s in seeds for a in anions]):
            oof[s][g == a] = p
    print(f"boosting fits done in {time.time() - t0:.0f}s")
    proj, params42 = {}, {}
    for lw in LAWS:
        params42[lw.name] = {}
        for s in seeds:
            p = proj[(lw.name, s)] = np.zeros(len(y))
            for il in names:
                idx = il_rows[il]
                th = fit_law(lw, np.clip(oof[s][idx], 0, 1), lnf[idx], it[idx], robust=False)
                p[idx] = lw.predict(th, lnf[idx], it[idx])
                if s == SEED:
                    params42[lw.name][il] = th
        for r in pal.itertuples():
            pal_rows.append(dict(law=lw.name, source="projected_loao", cation=r.cation, anion=r.anion, T_K=r.T_K,
                                 KH_exp_MPa=r.KH_CO2_exp_MPa,
                                 KH_MPa=lw.henry(params42[lw.name][il_of[(r.cation, r.anion)]], r.T_K)))
    pal_t = pd.DataFrame(pal_rows)
    pal_t["ratio"] = pal_t.KH_MPa / pal_t.KH_exp_MPa
    pal_t.to_csv(os.path.join(OUT, "physics_law_palomar.csv"), index=False, float_format="%.3f")
    print(f"\nHenry constants against Palomar et al. 2011 ({pal.shape[0]} ILs):")
    for (lname, src), d in pal_t.groupby(["law", "source"], sort=False):
        print(f"  {lname:6s} {src:15s} Spearman {spearmanr(d.KH_MPa, d.KH_exp_MPa)[0]:.2f}, ratio median "
              f"{d.ratio.median():.2f} (range {d.ratio.min():.2f}-{d.ratio.max():.2f}), mean |log10 ratio| "
              f"{np.abs(np.log10(d.ratio)).mean():.3f}")

    # 3. law boosting, seed 42
    ilidx = df.IL.map({n: k for k, n in enumerate(names)}).to_numpy()
    F = df.groupby("IL")[[c for c in cols if c not in ("Temperature_K", "Pressure_kPa")]].first().loc[names].to_numpy(float)
    il_anion = df.groupby("IL").anion.first().loc[names].to_numpy()
    rng, lawb = np.random.default_rng(SEED), np.zeros(len(y))
    for a in anions:
        TH = boost_law(F, ilidx, lnf, it, y, np.flatnonzero(il_anion != a), len(names), rng)
        te = np.flatnonzero(g == a)
        th = TH[ilidx[te]]
        lawb[te] = expit(np.exp(th[:, 0]) * lnf[te] - th[:, 1] - np.exp(th[:, 2]) * it[te])

    rows = [dict(method="boosting", seed=s, pooled=np.abs(oof[s] - y).mean()) for s in seeds]
    rows += [dict(method=f"projected_{ln}", seed=s, pooled=np.abs(p - y).mean()) for (ln, s), p in proj.items()]
    rows.append(dict(method="law_boosting", seed=SEED, pooled=np.abs(lawb - y).mean()))
    st = pd.DataFrame(rows)
    st.to_csv(os.path.join(OUT, "physics_law_seeds.csv"), index=False, float_format="%.5f")

    def per_anion(preds):
        return pd.concat([pd.Series(np.abs(p - y)).groupby(g).mean() for p in preds], axis=1).mean(1)
    by = pd.DataFrame({"n_points": df.groupby("anion").size(), "boosting": per_anion([oof[s] for s in seeds])})
    for lw in LAWS:
        by[f"projected_{lw.name}"] = per_anion([proj[(lw.name, s)] for s in seeds])
    by["law_boosting"] = per_anion([lawb])
    by.rename_axis("anion").reset_index().to_csv(os.path.join(OUT, "physics_law_by_anion.csv"), index=False,
                                                 float_format="%.4f")

    # physics check, seed 42: boosting curves vs the projected law on the same curves
    _init()
    X_all = _W["X"]
    iT, iP = cols.index("Temperature_K"), cols.index("Pressure_kPa")
    methods = ["boosting"] + [f"projected_{lw.name}" for lw in LAWS]
    counts = {m: {"P": [0, 0], "T": [0, 0]} for m in methods}
    for a in anions:
        m = HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, random_state=SEED).fit(X_all[g != a], y[g != a])
        for kind, Xg, il in curves(df, cols, a):
            lg, ig = np.log(fugacity(Xg[:, iT], Xg[:, iP])[1] / 1000), inv_t(Xg[:, iT])
            preds = [m.predict(Xg)] + [lw.predict(params42[lw.name][il], lg, ig) for lw in LAWS]
            for name, p in zip(methods, preds):
                counts[name][kind][0] += 1
                counts[name][kind][1] += violates(kind, p)
    v = pd.DataFrame([dict(method=k, P_curves=c["P"][0], P_violating=c["P"][1], T_curves=c["T"][0],
                           T_violating=c["T"][1]) for k, c in counts.items()])
    v.to_csv(os.path.join(OUT, "physics_law_violations.csv"), index=False)

    print("\npooled leave-one-anion-out MAE over seeds", seeds)
    print(st.groupby("method", sort=False).pooled.agg(["mean", "std", "min", "max"]).round(4).to_string())
    w = st[st.method != "law_boosting"].pivot(index="seed", columns="method", values="pooled")
    for lw in LAWS:
        c = f"projected_{lw.name}"
        print(f"{c} better than boosting with {(w[c] < w.boosting).sum()} of {len(w)} seeds")
    print("mean per-anion MAE:", by.drop(columns="n_points").mean().round(4).to_dict())
    print(f"\ncurves breaking the trend by more than {TOL}, seed 42:")
    print(v.to_string(index=False))
    print("\nper anion:")
    print(by.round(4).sort_values("boosting", ascending=False).to_string())


if __name__ == "__main__":
    main()
