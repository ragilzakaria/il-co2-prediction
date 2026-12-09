"""Roadmap step 4.2: CO2 Henry constants of the benchmark liquids from the MD free energies, against experiment,
Kerle et al. 2017 and the Henry law fitted to our data.

Reads calculations/md_henry/<system>/results/ (written by submit.sh and fe_analysis.py on Mahameru, copied back):
  fe_summary.tsv   dG_dec = G(CO2 decoupled) - G(CO2 coupled) by TI, BAR and MBAR (5-block standard errors), the
                   mean box volume of the coupled state, T
  bar.log          the same by gmx bar (independent implementation), for checking
Henry constant on the mole-fraction scale (x = CO2 per ion pair), as in Kerle et al. 2017:
    K_H = rho_ip k_B T exp(beta mu_ex),   mu_ex = -dG_dec,   rho_ip = ion pairs / volume
MBAR is the main estimate; TI and BAR should agree with it within about 2 standard errors.

References: data/literature_reference/raw/exp_henry_co2.csv (Anthony et al. 2005, Cadena et al. 2004, 25 C),
kerle2017_md_henry.csv (MD, 300 K, other force field and CO2 model details), paper/data/physics_law_fits.csv
(K_H at 298.15 K of the henry law fitted to our solubility data).

Output: calculations/md_henry/results.tsv

Run from the repository root:
    python scripts/analyze_md_henry.py
"""
import os
import re

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "calculations", "md_henry")
RAW = os.path.join(ROOT, "data", "literature_reference", "raw")
FITS = os.path.join(ROOT, "paper", "data", "physics_law_fits.csv")
NAMES = {"c4c1im": "[BMIM]", "BF4": "[BF4]", "PF6": "[PF6]", "ntf2": "[Tf2N]"}
KB_J, KB_KJ = 1.380649e-23, 0.008314462618


def gmx_bar_total(path):
    """Total dG (kJ/mol) and error from gmx bar's log, or NaN."""
    if not os.path.exists(path):
        return np.nan, np.nan
    txt = open(path).read()
    unit = 1.0
    m_unit = re.search(r"Final results in (\S+)", txt)
    tot = re.findall(r"^total\s+.*?DG\s+(-?[\d.]+)\s+\+/-\s+([\d.]+)", txt, re.M)
    if not tot:
        return np.nan, np.nan
    if m_unit and m_unit.group(1).startswith("kT"):
        T = float(re.search(r"temperature\s*[:=]?\s*([\d.]+)", txt, re.I).group(1)) if re.search(r"temperature", txt, re.I) else 298.15
        unit = KB_KJ * T
    return float(tot[-1][0]) * unit, float(tot[-1][1]) * unit


def main():
    systems = pd.read_csv(os.path.join(MD, "systems.tsv"), sep="\t")
    exp = pd.read_csv(os.path.join(RAW, "exp_henry_co2.csv"))
    exp25 = exp[exp.T_C == 25]
    kerle = pd.read_csv(os.path.join(RAW, "kerle2017_md_henry.csv"))
    fits = pd.read_csv(FITS)
    fits = fits[fits.law == "henry"]
    out = []
    for _, s in systems.iterrows():
        d = os.path.join(MD, s["name"], "results")
        p = os.path.join(d, "fe_summary.tsv")
        if not os.path.exists(p):
            print(f"{s['name']}: no results yet")
            continue
        fe = pd.read_csv(p, sep="\t", index_col=0)
        T, V = float(fe.loc["T_K", "dG_dec_kJ_mol"]), float(fe.loc["volume_nm3", "dG_dec_kJ_mol"])
        beta = 1 / (KB_KJ * T)
        rho = s.n_pairs / V * 1e27  # ion pairs per m^3
        cat, an = NAMES[s.cation], NAMES[s.anion]
        row = dict(system=s["name"], cation=cat, anion=an, T_K=T, rho_gcm3=s.n_pairs * s.M_gmol / 6.02214076e23 / (V * 1e-21))
        for m in ("MBAR", "BAR", "TI"):
            row[f"dG_{m}"], row[f"dG_{m}_se"] = fe.loc[m, "dG_dec_kJ_mol"], fe.loc[m, "se_kJ_mol"]
        row["dG_gmxbar"], row["dG_gmxbar_err"] = gmx_bar_total(os.path.join(d, "bar.log"))
        mu = -row["dG_MBAR"]
        kh = rho * KB_J * T * np.exp(beta * mu) / 1e5  # bar
        row.update(mu_ex=mu, KH_bar=kh, KH_se_bar=kh * beta * row["dG_MBAR_se"])
        e = exp25[(exp25.cation == cat) & (exp25.anion == an)].set_index("source_key")
        for src in ("anthony2005", "cadena2004"):
            row[f"KH_exp_{src}"] = e.H_bar.get(src, np.nan)
        row["KH_exp_dev_pct"] = 100 * (kh / row["KH_exp_anthony2005"] - 1)
        k = kerle[(kerle.cation == cat) & (kerle.anion == an) & (kerle.T_K == 300)]
        row["KH_kerle2017_300K"] = k.H_CO2_sim_bar.iloc[0] if len(k) else np.nan
        f = fits[(fits.cation == cat) & (fits.anion == an)]
        row["KH_our_data_fit"] = 10 * f.KH_298_MPa.iloc[0] if len(f) else np.nan
        out.append(row)
    t = pd.DataFrame(out)
    t.to_csv(os.path.join(MD, "results.tsv"), sep="\t", index=False, float_format="%.4g")
    if len(t):
        with pd.option_context("display.width", 220, "display.max_columns", 40):
            print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
