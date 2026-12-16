"""Roadmap step 4.4: MD features per liquid from the step 4.4 runs (calculations/md_features/submit.sh on Mahameru;
copy each finished liquid's results/ folder to calculations/md_features/<name>/results/ first).

Features (all from the 5 ns production at 298.15 K of ion pairs + 10 CO2):
  rho          box density (g/cm3; the 10 CO2 add about 0.3 % to the volume)
  vm_nm3       volume per ion pair (nm3)
  ffv          Bondi fractional free volume, 1 - 1.3 V_vdW / V (gmx freevolume, probe radius 0)
  cn_ca, cn_cc, cn_aa      anions around a cation, cations around a cation, anions around an anion
  cn_co2_a, cn_co2_c       anions and cations around a CO2
               (centre-of-mass coordination numbers at the first minimum of each RDF)
  mu_ex        CO2 excess chemical potential (kJ/mol) by Widom insertion, -RT ln(sum_f V_f <e^-bU>_f / sum_f V_f),
               with its bootstrap SE over frames and the share of the frame that weighs most (a convergence check)
  u_tot, u_vdw, u_coul  Boltzmann-weighted energy of the inserted CO2 (kJ/mol): total, Lennard-Jones, Coulomb
  H_bar        CO2 Henry constant at 298.15 K, rho_n R T exp(mu_ex / RT), rho_n = ion pairs per volume
Each run is also compared with published values where the reference table has them
(data/literature_reference/reference_values.csv): experimental density at 298 K, experimental CO2 Henry constant at
25 C, and the MD Henry constant of Kerle et al. at 300 K.

Usage: python scripts/extract_md_features.py [--md <folder>]   -> <folder>/features.csv (default calculations/md_features)
"""
import argparse
import os
import re

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "calculations", "md_features")
REF = os.path.join(ROOT, "data", "literature_reference", "reference_values.csv")
R = 8.314462618e-3  # kJ/mol/K
NA = 6.02214076e23


def xvg(path):
    """Data and legends (s0, s1, ...) of a GROMACS .xvg file."""
    legends, rows = {}, []
    for line in open(path):
        m = re.match(r'@\s+s(\d+)\s+legend\s+"(.*)"', line)
        if m:
            legends[int(m.group(1))] = m.group(2)
        elif not line.startswith(("#", "@")):
            rows.append([float(x) for x in line.split()])
    return np.array(rows), legends


def first_min(r, g, rmin=0.3, rpeak_max=1.2, smooth_nm=0.08, half_width_nm=0.05):
    """r of the first minimum after the first peak (largest g between rmin and rpeak_max): the first point of the
    smoothed RDF (moving average over smooth_nm) that is below 1 and the lowest within +-half_width_nm.
    Checked on the four 20 ns step 4.1 runs: without smoothing, bin-to-bin noise stops the search early (0.69 instead
    of 0.80 nm for the cation-anion RDF of [BMIM][BF4]), which lowers the coordination number by 15 %. With 0.08 nm,
    the scatter of the coordination numbers between 5 ns windows (from the minimum moving and from the RDF) is 0.29
    (cation-anion) and 0.18 (anion-anion) of their spread between [BMIM][BF4], [PF6] and [Tf2N]; the spread over the
    81 liquids, with different cations too, is larger."""
    dr = r[1] - r[0]
    w = max(1, int(round(smooth_nm / dr)))
    gs = np.convolve(g, np.ones(w) / w, mode="same")
    k = max(1, int(round(half_width_nm / dr)))
    i0 = np.searchsorted(r, rmin)
    ip = i0 + int(np.argmax(gs[i0:np.searchsorted(r, rpeak_max)]))
    for j in range(ip + 1, len(gs) - k):
        if gs[j] < 1.0 and gs[j] <= gs[max(0, j - k):j + k + 1].min():
            return r[j]
    return r[-k - 1]


def cn_at_min(res, rdf, cn, col):
    g, _ = xvg(os.path.join(res, rdf))
    c, _ = xvg(os.path.join(res, cn))
    r_min = first_min(g[:, 0], g[:, col])
    return float(np.interp(r_min, c[:, 0], c[:, col])), float(r_min)


def widom(res, T, rng=np.random.default_rng(0)):
    a, leg = xvg(os.path.join(res, "tpi.xvg"))
    w, v = a[:, 3], a[:, 4]  # per frame <exp(-beta U)> and volume (columns s2, s3 after time)
    mu = lambda i: -R * T * np.log((v[i] * w[i]).sum() / v[i].sum())
    idx = np.arange(len(w))
    out = {"frames": len(w), "mu_ex": mu(idx),
           "mu_se": float(np.std([mu(rng.integers(0, len(w), len(w))) for _ in range(2000)])),
           "top_frame_share": float(np.max(v * w) / (v * w).sum())}
    # energies, per frame <U_x exp(-beta U)> (column s + 1): s4 the total U, s5 "VdW rest" and s6 "disp c"
    # (dispersion correction) the Lennard-Jones part; the listed Coulomb terms (s7, s8) add up to about 3 % less than
    # the total minus Lennard-Jones (GROMACS 2023.3, checked on the step 4.1 test), so u_coul is taken as that remainder
    bw = lambda col: (v * a[:, col]).sum() / (v * w).sum()
    out["u_tot"] = bw(5)
    out["u_vdw"] = sum(bw(s + 1) for s, name in leg.items() if s >= 5 and ("VdW" in name or "disp" in name))
    out["u_coul"] = out["u_tot"] - out["u_vdw"]
    return out


def main():
    global MD
    ap = argparse.ArgumentParser()
    ap.add_argument("--md", default=MD, help="folder with systems.tsv and <name>/results/")
    MD = ap.parse_args().md
    systems = pd.read_csv(os.path.join(MD, "systems.tsv"), sep="\t")
    rows = []
    for _, s in systems.iterrows():
        res = os.path.join(MD, s["name"], "results")
        if not os.path.exists(os.path.join(res, "done")):
            continue
        info = dict(l.split(maxsplit=1) for l in open(os.path.join(res, "run_info.txt")).read().splitlines())
        n, T = int(info["n_pairs"]), float(s.T_K)
        e, _ = xvg(os.path.join(res, "energy.xvg"))
        f = {"name": s["name"], "IL": s.IL, "cation": s.cation_ion, "anion": s.anion_ion, "ff": s.ff,
             "dt_ps": float(info["dt_ps"]), "n_pairs": n,
             "rho": e[:, 1].mean() / 1000.0, "vm_nm3": e[:, 2].mean() / n}
        ffv, _ = xvg(os.path.join(res, "ffv.xvg"))
        f["ffv"] = float(np.mean(1.0 - 1.3 * (1.0 - ffv[:, 1] / 100.0)))
        f["cn_ca"], f["rmin_ca"] = cn_at_min(res, "rdf_cat.xvg", "cn_cat.xvg", 1)
        f["cn_cc"], f["rmin_cc"] = cn_at_min(res, "rdf_cat.xvg", "cn_cat.xvg", 2)
        f["cn_aa"], f["rmin_aa"] = cn_at_min(res, "rdf_an.xvg", "cn_an.xvg", 1)
        f["cn_co2_a"], f["rmin_co2_a"] = cn_at_min(res, "rdf_co2.xvg", "cn_co2.xvg", 1)
        f["cn_co2_c"], f["rmin_co2_c"] = cn_at_min(res, "rdf_co2.xvg", "cn_co2.xvg", 2)
        f.update(widom(res, T))
        rho_n = 1.0 / (f["vm_nm3"] * 1e-27 * NA)  # ion pairs, mol/m3
        f["H_bar"] = rho_n * R * 1e3 * T * np.exp(f["mu_ex"] / (R * T)) / 1e5
        rows.append(f)
    if not rows:
        print(f"no finished liquids in {MD} yet")
        return
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(MD, "features.csv"), index=False, float_format="%.5g")
    print(f"{len(t)} of {len(systems)} liquids -> {os.path.join(MD, 'features.csv')}")

    # checks against published values
    ref = pd.read_csv(REF)
    exp_rho = (ref[(ref.quantity == "density") & (ref.conditions == "298 K")]
               .groupby(["cation", "anion"]).experiment_same_conditions.first().rename("rho_exp"))
    exp_h = (ref[(ref.category == "experiment") & (ref.quantity == "CO2 Henry constant") & (ref.conditions == "T = 25 C")]
             .groupby(["cation", "anion"]).value.first().rename("H_exp_25C"))
    md_h = (ref[(ref.category == "MD bulk liquid") & (ref.quantity == "CO2 Henry constant") &
                ref.conditions.str.startswith("T = 300 K")].groupby(["cation", "anion"]).value.first().rename("H_md_300K"))
    c = t.join(exp_rho, on=["cation", "anion"]).join(exp_h, on=["cation", "anion"]).join(md_h, on=["cation", "anion"])
    c["rho_dev_pct"] = 100 * (c.rho / c.rho_exp - 1)
    show = c[c[["rho_exp", "H_exp_25C", "H_md_300K"]].notna().any(axis=1)]
    with pd.option_context("display.width", 200, "display.float_format", "{:.3g}".format):
        print(show[["IL", "ff", "rho", "rho_exp", "rho_dev_pct", "H_bar", "H_exp_25C", "H_md_300K", "mu_se",
                    "top_frame_share"]].to_string(index=False))
    c.to_csv(os.path.join(MD, "features_vs_reference.csv"), index=False, float_format="%.5g")


if __name__ == "__main__":
    main()
