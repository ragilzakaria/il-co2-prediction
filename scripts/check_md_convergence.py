"""Step 4.4 protocol design: how many ns of NPT production do the MD features need?

Reads the block-wise GROMACS analysis of the finished step 4.1 production runs (20 ns each, made on Mahameru by
calculations/md_forcefield/convergence.sh and tpi_test.sh, copied to calculations/md_forcefield/<system>/conv and
<system>/tpi) and reports, for each feature and window length w (ns):
  - drift: the feature from the first w ns against the full 20 ns;
  - noise: the spread (SD) of the feature over the 20/w non-overlapping w-ns windows of the run, i.e. what one
    run of length w would scatter by;
  - signal: the SD of the 20 ns feature across the three CL&P liquids ([BMIM][BF4], [PF6], [Tf2N]; same cation,
    so a conservative stand-in for the spread across the 110 dataset liquids).
A window is long enough when noise / signal < 0.1 for every feature.

Features: density; Bondi fractional free volume (FFV = 1 - 1.3 V_vdW / V, from gmx freevolume with probe radius 0);
cation-anion, cation-cation and anion-anion centre-of-mass RDFs (first-peak position and height, and the
coordination number at the first minimum of the 20 ns RDF); and, where the Widom test was run, the CO2 excess
chemical potential and the Henry constant H = rho_n R T exp(mu_ex / RT).

Usage: python scripts/check_md_convergence.py   (writes calculations/md_forcefield/convergence_*.csv)
"""
import os

import numpy as np
import pandas as pd

ROOT = os.path.join(os.path.dirname(__file__), "..", "calculations", "md_forcefield")
SYSTEMS = pd.read_csv(os.path.join(ROOT, "systems.tsv"), sep="\t").set_index("name")
CLP = ["bmim_bf4_clp", "bmim_pf6_clp", "bmim_tf2n_clp"]  # the "signal" set
NB = 20  # 1 ns blocks
WINDOWS = [1, 2, 4, 5, 10, 20]
R = 8.314462618e-3  # kJ/mol/K
T = 298.15


def xvg(path):
    return np.loadtxt([l for l in open(path) if not l.startswith(("#", "@"))])


def first_peak_min(r, g, rmin=0.3):
    """Index of the first peak (largest g beyond rmin before g falls below 1 again) and of the next minimum."""
    i0 = np.searchsorted(r, rmin)
    ip = i0 + int(np.argmax(g[i0:np.searchsorted(r, 1.2)]))
    j = ip + 1
    while j < len(g) - 2 and not (g[j] <= g[j - 1] and g[j] <= g[j + 1] and g[j] < 1.0):
        j += 1
    return ip, j


def rdf_blocks(d, nb=NB):
    """Per block: r, g_ca, g_cc, g_aa, cn_ca, cn_cc, cn_aa (arrays on the same r grid)."""
    out = []
    for k in range(nb):
        c, a = xvg(f"{d}/rdf_c_b{k}.xvg"), xvg(f"{d}/rdf_a_b{k}.xvg")
        nc, na = xvg(f"{d}/cn_c_b{k}.xvg"), xvg(f"{d}/cn_a_b{k}.xvg")
        out.append(np.vstack([c[:, 0], c[:, 1], c[:, 2], a[:, 1], nc[:, 1], nc[:, 2], na[:, 1]]))
    return np.array(out)  # (NB, 7, nr)


def rdf_features(blocks, ref_mins):
    """Features from the average of the given blocks; coordination numbers at the 20 ns first minima."""
    m = blocks.mean(axis=0)
    r = m[0]
    f = {}
    for name, gi, ci in [("ca", 1, 4), ("cc", 2, 5), ("aa", 3, 6)]:
        ip, _ = first_peak_min(r, m[gi])
        f[f"{name}_rpeak"] = r[ip]
        f[f"{name}_gpeak"] = m[gi][ip]
        f[f"{name}_cn"] = np.interp(ref_mins[name], r, m[ci])
    return f


def series_mean(t, y, t0, t1):
    s = (t >= t0) & (t < t1)
    return y[s].mean()


def features_window(sysd, t0, t1, blocks, ref_mins, dens, ffv):
    f = {"rho": series_mean(dens[:, 0], dens[:, 1], t0 * 1000, t1 * 1000) / 1000.0}
    f["ffv"] = series_mean(ffv[:, 0], 1.0 - 1.3 * (1.0 - ffv[:, 1] / 100.0), t0 * 1000, t1 * 1000)
    f.update(rdf_features(blocks[t0:t1], ref_mins))
    return f


def tpi_summary(s, root):
    """mu_ex (kJ/mol) and Henry constant (bar) with bootstrap SE over frames, from the long Widom run
    (tpi_full: 201 frames x 10^6 insertions, checks44.sh) if present, else the short test (tpi: 21 x 10^5)."""
    for sub in ("tpi_full", "tpi"):
        p = os.path.join(root, sub, "tpi.xvg")
        if os.path.exists(p):
            break
    else:
        return None
    a = xvg(p)
    w, v = a[:, 3], a[:, 4]  # per frame <exp(-beta U)> and V
    rho = SYSTEMS.loc[s, "rho_exp_gcm3"]  # replaced below by the simulated density
    rng = np.random.default_rng(0)

    def mu(idx):
        return -R * T * np.log((v[idx] * w[idx]).sum() / v[idx].sum())

    m = mu(np.arange(len(w)))
    bs = [mu(rng.integers(0, len(w), len(w))) for _ in range(2000)]
    by_n = {f"mu_first{n}": mu(np.arange(n)) for n in (25, 50, 100) if n < len(w)}
    per_frame = -R * T * np.log(np.maximum(w, 1e-300))
    top = np.sort(v * w)[::-1]
    return {"frames": len(w), "mu_ex": m, "mu_se": np.std(bs), "mu_frame_min": per_frame.min(),
            "mu_frame_max": per_frame.max(), "top_frame_share": top[0] / top.sum(), "run": sub, **by_n, "rho_unused": rho}


def main():
    rows, drift, tpi = [], [], []
    feats_full = {}
    for s in SYSTEMS.index:
        d = os.path.join(ROOT, s, "conv")
        if not os.path.exists(f"{d}/rdf_a_b{NB - 1}.xvg") or not os.path.exists(f"{d}/ffv_r0.xvg"):
            print(f"{s}: analysis not complete, skipped")
            continue
        blocks = rdf_blocks(d)
        m = blocks.mean(axis=0)
        ref_mins = {n: m[0][first_peak_min(m[0], m[gi])[1]] for n, gi in [("ca", 1), ("cc", 2), ("aa", 3)]}
        dens, ffv = xvg(f"{d}/density_prod.xvg"), xvg(f"{d}/ffv_r0.xvg")
        full = features_window(d, 0, NB, blocks, ref_mins, dens, ffv)
        feats_full[s] = full
        for w in WINDOWS:
            wins = [features_window(d, k, k + w, blocks, ref_mins, dens, ffv) for k in range(0, NB - w + 1, w)]
            prefix = wins[0]
            for f in full:
                vals = np.array([x[f] for x in wins])
                rows.append({"system": s, "feature": f, "window_ns": w, "n_windows": len(wins),
                             "first_window": prefix[f], "full_20ns": full[f],
                             "drift": prefix[f] - full[f], "noise_sd": vals.std(ddof=1) if len(vals) > 1 else np.nan})
        # equilibration: density in 0.5 ns chunks of the 5 ns NPT run after cooling, against production
        eq = xvg(f"{d}/density_eq.xvg")
        for t0 in np.arange(0, 5000, 500):
            drift.append({"system": s, "eq_chunk_ns": f"{t0 / 1000:.1f}-{(t0 + 500) / 1000:.1f}",
                          "rho_eq_chunk": series_mean(eq[:, 0], eq[:, 1], t0, t0 + 500) / 1000.0,
                          "rho_prod": full["rho"]})
        t = tpi_summary(s, os.path.join(ROOT, s))
        if t:
            rho_n = full["rho"] * 1000.0 / SYSTEMS.loc[s, "M_gmol"] * 1000.0  # mol/m3 of ion pairs
            t["rho_sim"] = full["rho"]
            t["henry_bar"] = rho_n * R * 1000.0 * T * np.exp(t["mu_ex"] / (R * T)) / 1e5
            t["henry_lo"] = rho_n * R * 1000.0 * T * np.exp((t["mu_ex"] - t["mu_se"]) / (R * T)) / 1e5
            t["henry_hi"] = rho_n * R * 1000.0 * T * np.exp((t["mu_ex"] + t["mu_se"]) / (R * T)) / 1e5
            t.pop("rho_unused")
            tpi.append({"system": s, **t})

    df = pd.DataFrame(rows)
    sig = {f: np.std([feats_full[s][f] for s in CLP if s in feats_full], ddof=1)
           for f in df.feature.unique()} if all(s in feats_full for s in CLP) else {}
    df["signal_sd"] = df.feature.map(sig)
    df["noise_to_signal"] = df.noise_sd / df.signal_sd
    df.to_csv(os.path.join(ROOT, "convergence_windows.csv"), index=False, float_format="%.5g")
    pd.DataFrame(drift).to_csv(os.path.join(ROOT, "convergence_equilibration.csv"), index=False, float_format="%.5g")
    if tpi:
        pd.DataFrame(tpi).to_csv(os.path.join(ROOT, "convergence_tpi.csv"), index=False, float_format="%.5g")

    # 2 fs time step (checks44.sh): 5 ns of [BMIM][BF4] CL&P at 2 fs against the 20 ns at 1 fs, in units of the
    # spread of 5 ns windows of the 1 fs run (|z| < 2: no detectable difference)
    d2 = os.path.join(ROOT, "bmim_bf4_clp_2fs", "conv")
    if os.path.exists(f"{d2}/ffv_r0.xvg") and "bmim_bf4_clp" in feats_full:
        d1 = os.path.join(ROOT, "bmim_bf4_clp", "conv")
        m1 = rdf_blocks(d1).mean(axis=0)
        ref_mins = {k: m1[0][first_peak_min(m1[0], m1[gi])[1]] for k, gi in [("ca", 1), ("cc", 2), ("aa", 3)]}
        b2 = rdf_blocks(d2, 5)
        f2 = features_window(d2, 0, 5, b2, ref_mins, xvg(f"{d2}/density_prod.xvg"), xvg(f"{d2}/ffv_r0.xvg"))
        w5 = df[(df.system == "bmim_bf4_clp") & (df.window_ns == 5)].set_index("feature")
        cmp = pd.DataFrame({"fs1_20ns": feats_full["bmim_bf4_clp"], "fs2_5ns": f2})
        cmp["diff"] = cmp.fs2_5ns - cmp.fs1_20ns
        cmp["noise_sd_5ns_1fs"] = w5.noise_sd
        cmp["z"] = cmp["diff"] / cmp.noise_sd_5ns_1fs
        cmp.to_csv(os.path.join(ROOT, "convergence_2fs.csv"), float_format="%.5g")
        print("\n2 fs (5 ns) against 1 fs (20 ns), [BMIM][BF4] CL&P:")
        print(cmp.round(4).to_string())

    pd.set_option("display.width", 200)
    print("\n20 ns values:")
    print(pd.DataFrame(feats_full).T.round(4).to_string())
    if sig:
        print("\nnoise / signal (max over the CL&P systems), by window length:")
        t = df[df.system.isin(CLP)].pivot_table(index="feature", columns="window_ns", values="noise_to_signal",
                                                aggfunc="max")
        print(t.round(3).to_string())
        print("\n|drift| / signal of the first-w-ns value (max over the CL&P systems):")
        df["drift_to_signal"] = df.drift.abs() / df.signal_sd
        print(df[df.system.isin(CLP)].pivot_table(index="feature", columns="window_ns", values="drift_to_signal",
                                                  aggfunc="max").round(3).to_string())
    print("\nequilibration (density after cooling, g/cm3):")
    print(pd.DataFrame(drift).pivot(index="eq_chunk_ns", columns="system", values="rho_eq_chunk").round(4).to_string())
    if tpi:
        print("\nWidom CO2 insertion:")
        print(pd.DataFrame(tpi).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
