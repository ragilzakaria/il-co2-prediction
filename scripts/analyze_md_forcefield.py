"""Roadmap step 4.1: density and viscosity of the benchmark liquids against Doherty et al. 2017 and experiment.

Reads calculations/md_forcefield/<system>/results/ (written by submit.sh on Mahameru and copied back):
  prod_Density.xvg      density during the 20 ns NPT production (kg/m3), first 2 ns dropped
  visc_<a>.xvg          1/Viscosity (1/(Pa s)) and temperature of the 30 ns periodic-perturbation run with
                        acceleration amplitude a (nm/ps^2), first 1 ns dropped
Viscosity per amplitude = 1 / mean(1/Viscosity). The liquid's viscosity is the weighted mean over the Newtonian
plateau: amplitudes are taken from the smallest up while each agrees with the mean of those before it within twice
the combined standard error; the first one that does not (shear thinning) and every larger one are left out.
(A straight line through all amplitudes, the extrapolation of Doherty et al. 2017, is pulled down by shear-thinned
points: for OPLS [BMIM][BF4] 0.03 nm/ps^2 already gives 73 cP against 100-105 cP at 0.01 and 0.02.) Errors are
standard errors over 5 blocks.

Reference: data/literature_reference/raw/doherty2017_md.csv (simulated with OPLS-2009IL, full and 0.8-scaled
charges, and experiment, 298 K).

Output: calculations/md_forcefield/results.tsv

Run from the repository root:
    python scripts/analyze_md_forcefield.py
"""
import os

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "calculations", "md_forcefield")
REF = os.path.join(ROOT, "data", "literature_reference", "raw", "doherty2017_md.csv")
NAMES = {"BMIM": "[BMIM]", "c4c1im": "[BMIM]", "BF4": "[BF4]", "PF6": "[PF6]", "ntf2": "[Tf2N]", "NTF2": "[Tf2N]"}


def xvg(path):
    return np.loadtxt([l for l in open(path) if not l.startswith(("#", "@"))])


def xvg_columns(path):
    """Data columns of a gmx energy .xvg by legend (gmx writes the terms in its own order, not the order asked for)."""
    names = [l.split('"')[1] for l in open(path) if l.startswith("@ s") and "legend" in l]
    v = xvg(path)
    return v[:, 0], {n: v[:, i + 1] for i, n in enumerate(names)}


def blocks(x, n=5):
    """Mean and standard error over n contiguous blocks."""
    b = np.array([c.mean() for c in np.array_split(x, n)])
    return x.mean(), b.std(ddof=1) / np.sqrt(n)


def viscosity(d):
    rows = []
    for f in sorted(os.listdir(d)):
        if not (f.startswith("visc_") and f.endswith(".xvg")):
            continue
        a = float(f[5:-4])
        t, c = xvg_columns(os.path.join(d, f))
        keep = t - t[0] >= 1000  # drop the first ns while the velocity profile builds up
        inv, inv_se = blocks(c["1/Viscosity"][keep])
        eta = 1e3 / inv  # Pa s -> cP
        rows.append(dict(a=a, eta_cP=eta, se=eta * inv_se / inv, T=c["Temperature"][keep].mean()))
    return pd.DataFrame(rows)


def main():
    systems = pd.read_csv(os.path.join(MD, "systems.tsv"), sep="\t")
    ref = pd.read_csv(REF)
    out = []
    for _, s in systems.iterrows():
        d = os.path.join(MD, s["name"], "results")
        if not os.path.isdir(d):
            print(f"{s['name']}: no results yet")
            continue
        cat, an = NAMES[s.cation], NAMES[s.anion]
        r = ref[(ref.cation == cat) & (ref.anion == an)].set_index("property")
        row = dict(system=s["name"], ff=s.ff, cation=cat, anion=an)
        p = os.path.join(d, "prod_Density.xvg")
        if os.path.exists(p):
            v = xvg(p)
            rho, se = blocks(v[v[:, 0] - v[0, 0] >= 2000, 1] / 1000)
            row.update(rho=rho, rho_se=se, rho_exp=r.experiment.get("density"),
                       rho_doherty08=r["sim_0.8xOPLS-2009IL"].get("density"))
            row["rho_dev_exp_pct"] = 100 * (rho / row["rho_exp"] - 1)
        v = viscosity(d)
        if len(v):
            for _, x in v.iterrows():
                row[f"eta_a{x.a:g}"] = x.eta_cP
            row["T_visc_max"] = v["T"].max()
            v = v.sort_values("a").reset_index(drop=True)
            n = 1
            while n < len(v):
                w = 1 / v.se[:n] ** 2
                m, m_se = np.sum(w * v.eta_cP[:n]) / w.sum(), 1 / np.sqrt(w.sum())
                if abs(v.eta_cP[n] - m) > 2 * np.hypot(v.se[n], m_se):
                    break
                n += 1
            w = 1 / v.se[:n] ** 2
            row.update(eta=np.sum(w * v.eta_cP[:n]) / w.sum(), eta_se=1 / np.sqrt(w.sum()),
                       a_plateau_max=v.a[n - 1], a_thinning=v.a[n] if n < len(v) else np.nan)
            row.update(eta_exp=r.experiment.get("viscosity"), eta_doherty08=r["sim_0.8xOPLS-2009IL"].get("viscosity"))
            row["eta_dev_exp_pct"] = 100 * (row["eta"] / row["eta_exp"] - 1)
            row["eta_dev_doherty_pct"] = 100 * (row["eta"] / row["eta_doherty08"] - 1)
        out.append(row)
    t = pd.DataFrame(out)
    t.to_csv(os.path.join(MD, "results.tsv"), sep="\t", index=False, float_format="%.4g")
    with pd.option_context("display.width", 200, "display.max_columns", 30):
        print(t.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
