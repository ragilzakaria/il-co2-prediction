"""Check our CO2 enthalpies of solution against published values (roadmap step 5.4, open item "a direct check
against published Delta H values").

Ours: Delta H_sol = -R h1 of the henry law of scripts/check_physics_law.py (ln K_H = h0 + h1 * 1000 (1/298.15 - 1/T),
fugacity basis, two-term non-ideality in x), fitted per IL to the measured x(CO2). Three variants:
  all       every data point of the IL (the value in paper/data/physics_law_fits.csv)
  window    only points within the publication's temperature window (+- 3 K), so both slopes cover the same range
  others    the window fit without the publication's own data sets (same DOI), so the two values are independent
The published values are van 't Hoff slopes of low-pressure Henry constants over 10-50 or 25-70 C:
data/literature_reference/raw/exp_dHsol_co2.csv (Anthony et al. 2005, Cadena et al. 2004, Finotello et al. 2008).

Output: paper/data/dHsol_check.csv

Run from the repository root:
    python scripts/check_dHsol.py
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_physics_law import R, HenryLaw, fit_law, inv_t  # noqa: E402
from check_sigma_moments_feature import prepare  # noqa: E402
from co2_fugacity import fugacity  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LIT = os.path.join(ROOT, "data", "literature_reference", "raw", "exp_dHsol_co2.csv")
DOI = {"anthony2005": "10.1021/jp046404l", "cadena2004": "10.1021/ja039615x", "finotello2008": "10.1021/ie0704142"}
OUT = os.path.join(ROOT, "paper", "data", "dHsol_check.csv")
LAW = HenryLaw()
PAD = 3.0  # K around the publication's temperature window


def dh(y, lnf, it):
    """Delta H (kJ/mol) of the henry law fitted to these points."""
    th = fit_law(LAW, y, lnf, it)
    return -R * LAW.describe(th)["h1"]


def main():
    df, y, _, _ = prepare()
    T, P = df.Temperature_K.to_numpy(), df.Pressure_kPa.to_numpy()
    lnf, it = np.log(fugacity(T, P)[1] / 1000), inv_t(T)
    doi = df.ref_doi.fillna("").str.lower().str.strip().to_numpy()
    lit = pd.read_csv(LIT)
    out = []
    for r in lit.itertuples():
        m = ((df.cation == r.cation) & (df.anion == r.anion)).to_numpy()
        lo, hi = (float(v) + 273.15 for v in r.T_range_C.split("-"))
        win = m & (T >= lo - PAD) & (T <= hi + PAD)
        own = np.array([DOI[r.source_key] in d for d in doi])
        row = dict(cation=r.cation, anion=r.anion, source=r.source_key, dH_lit=r.dH_kJ_mol,
                   dH_lit_unc=r.uncertainty_kJ_mol, T_range_C=r.T_range_C, n_all=int(m.sum()),
                   own_points_in_data=int((m & own).sum()))
        for name, sel in (("all", m), ("window", win), ("others", win & ~own)):
            idx = np.flatnonzero(sel)
            span = np.ptp(T[idx]) if len(idx) else 0.0
            row[f"n_{name}"] = len(idx)
            row[f"Tspan_{name}"] = span
            row[f"dH_{name}"] = dh(y[idx], lnf[idx], it[idx]) if len(idx) >= 4 and span >= 10 else np.nan
        out.append(row)
    t = pd.DataFrame(out)
    for v in ("all", "window", "others"):
        t[f"diff_{v}"] = t[f"dH_{v}"] - t.dH_lit
    t.to_csv(OUT, index=False, float_format="%.3f")
    with pd.option_context("display.width", 220, "display.max_columns", 30):
        print(t[["cation", "anion", "source", "dH_lit", "dH_lit_unc", "own_points_in_data", "n_all", "dH_all",
                 "n_window", "dH_window", "n_others", "dH_others"]].round(2).to_string(index=False))
    for v in ("all", "window", "others"):
        d = t[f"diff_{v}"].dropna()
        print(f"{v:7s}: n {len(d):2d}, mean diff {d.mean():+.2f}, mean |diff| {d.abs().mean():.2f}, "
              f"max |diff| {d.abs().max():.2f} kJ/mol; Spearman vs published "
              f"{t[['dH_' + v, 'dH_lit']].dropna().corr('spearman').iloc[0, 1]:.2f}")


if __name__ == "__main__":
    main()
