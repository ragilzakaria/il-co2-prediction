"""Free energy of decoupling one CO2 from the liquid, from the lambda windows of one system (numpy only; runs on
Mahameru at the end of submit.sh, or anywhere with the lam_*/fep.xvg files):

    python3 fe_analysis.py <system folder> [--skip 1000]

Reads lam_<i>/fep.xvg (dH/dlambda of the coul and vdw components and the energy differences to all 21 states, every
1 ps), drops the first --skip ps of every window, and computes dG_dec = G(decoupled) - G(coupled) three ways:
  TI     trapezoid rule over the lambda path, per component
  BAR    Bennett acceptance ratio between neighbouring states, summed
  MBAR   all states together (self-consistent equations, log-sum-exp)
Errors: standard error over 5 contiguous time blocks (each method rerun per block). Also writes the mean box volume
(from the pV column, at 1 bar) of the coupled state, and per-window means for checking.

Output: <system>/results/fe_summary.tsv (method, dG_kJ_mol, se) and <system>/results/fe_windows.tsv
"""
import glob
import os
import re
import sys

import numpy as np

KB = 0.008314462618  # kJ/mol/K
BAR_NM3 = 0.0602214076  # kJ/mol per (bar nm^3)


def read_xvg(path):
    legends, rows = [], []
    for line in open(path):
        if line.startswith("@ s") and "legend" in line:
            legends.append(line.split('"')[1])
        elif not line.startswith(("#", "@")):
            rows.append(line.split())
    return legends, np.array(rows, float)


def lambda_vectors(mdp):
    txt = open(mdp).read()
    get = lambda k: np.array(re.search(rf"^{k}\s*=\s*([^;\n]+)", txt, re.M).group(1).split(), float)
    return get("coul-lambdas"), get("vdw-lambdas")


def load(d, skip):
    wins = sorted(glob.glob(os.path.join(d, "lam_*", "fep.xvg")), key=lambda p: int(p.split("lam_")[1].split("/")[0]))
    coul, vdw = lambda_vectors(os.path.join(d, "lam_0", "fep.mdp"))
    K = len(coul)
    assert len(wins) == K, f"{len(wins)} windows found, {K} states in the mdp"
    T = float(re.search(r"^ref-t\s*=\s*(\S+)", open(os.path.join(d, "lam_0", "fep.mdp")).read(), re.M).group(1))
    data = []
    for k, w in enumerate(wins):
        leg, x = read_xvg(w)
        x = x[x[:, 0] - x[0, 0] >= skip]
        dcol = [i + 1 for i, l in enumerate(leg) if "/d" in l and "coul" in l]
        vcol = [i + 1 for i, l in enumerate(leg) if "/d" in l and "vdw" in l]
        hcol = [i + 1 for i, l in enumerate(leg) if " to (" in l or " to " in l and "(" in l]
        pcol = [i + 1 for i, l in enumerate(leg) if l.startswith("pV")]
        assert len(dcol) == len(vcol) == 1 and len(hcol) == K, (w, leg[:4], len(hcol))
        data.append(dict(t=x[:, 0], dc=x[:, dcol[0]], dv=x[:, vcol[0]], dH=x[:, hcol], pV=x[:, pcol[0]] if pcol else None))
    return coul, vdw, T, data


def ti(coul, vdw, data):
    mc = np.array([w["dc"].mean() for w in data])
    mv = np.array([w["dv"].mean() for w in data])
    return float(np.sum(0.5 * (mc[1:] + mc[:-1]) * np.diff(coul) + 0.5 * (mv[1:] + mv[:-1]) * np.diff(vdw)))


def bar_pair(w_f, w_r):
    """BAR free energy (kT) from forward work w_f (i -> i+1, sampled at i) and reverse work w_r (i+1 -> i, at i+1)."""
    M = np.log(len(w_f) / len(w_r))

    def g(df):  # log sum_f fermi(M + w_f - df) - log sum_r fermi(-M + w_r + df): rises with df, zero at the answer
        return np.logaddexp.reduce(-np.logaddexp(0, M + w_f - df)) - np.logaddexp.reduce(-np.logaddexp(0, -M + w_r + df))

    lo, hi = min(w_f.min(), -w_r.max()) - 50, max(w_f.max(), -w_r.min()) + 50
    for _ in range(200):  # bisection: robust for any overlap
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if g(mid) < 0 else (lo, mid)
        if hi - lo < 1e-10:
            break
    return 0.5 * (lo + hi)


def bar(data, beta):
    tot = 0.0
    for i in range(len(data) - 1):
        w_f = beta * data[i]["dH"][:, i + 1]
        w_r = beta * data[i + 1]["dH"][:, i]
        tot += bar_pair(w_f, w_r)
    return tot / beta


def mbar(data, beta, tol=1e-10):
    u = np.vstack([beta * w["dH"] for w in data])  # (N samples, K states), per-sample shift is irrelevant
    N = np.array([len(w["dH"]) for w in data], float)
    K = u.shape[1]
    f = np.zeros(K)
    logN = np.log(N)
    for _ in range(20000):
        den = np.logaddexp.reduce(logN + f - u, axis=1)          # log sum_k N_k exp(f_k - u_k(x_n))
        f_new = -np.logaddexp.reduce(-u - den[:, None], axis=0)
        f_new -= f_new[0]
        if np.abs(f_new - f).max() < tol:
            f = f_new
            break
        f = f_new
    return (f[-1] - f[0]) / beta


def blocks(data, n=5):
    out = []
    for b in range(n):
        sub = []
        for w in data:
            idx = np.array_split(np.arange(len(w["t"])), n)[b]
            sub.append({k: (v[idx] if isinstance(v, np.ndarray) else v) for k, v in w.items()})
        out.append(sub)
    return out


def main():
    d = sys.argv[1]
    skip = float(sys.argv[sys.argv.index("--skip") + 1]) if "--skip" in sys.argv else 1000.0
    coul, vdw, T, data = load(d, skip)
    beta = 1 / (KB * T)
    methods = {"TI": lambda x: ti(coul, vdw, x), "BAR": lambda x: bar(x, beta), "MBAR": lambda x: mbar(x, beta)}
    rows = []
    for name, fn in methods.items():
        full = fn(data)
        per = np.array([fn(b) for b in blocks(data)])
        rows.append((name, full, per.std(ddof=1) / np.sqrt(len(per))))
    vol = data[0]["pV"].mean() / BAR_NM3 if data[0]["pV"] is not None else np.nan
    os.makedirs(os.path.join(d, "results"), exist_ok=True)
    with open(os.path.join(d, "results", "fe_summary.tsv"), "w") as fo:
        fo.write("method\tdG_dec_kJ_mol\tse_kJ_mol\n")
        for r in rows:
            fo.write(f"{r[0]}\t{r[1]:.4f}\t{r[2]:.4f}\n")
        fo.write(f"volume_nm3\t{vol:.4f}\t\nT_K\t{T}\t\nskip_ps\t{skip}\t\nn_samples_per_window\t{len(data[0]['t'])}\t\n")
    with open(os.path.join(d, "results", "fe_windows.tsv"), "w") as fo:
        fo.write("state\tcoul_lambda\tvdw_lambda\tmean_dHdl_coul\tmean_dHdl_vdw\tn\n")
        for k, w in enumerate(data):
            fo.write(f"{k}\t{coul[k]}\t{vdw[k]}\t{w['dc'].mean():.4f}\t{w['dv'].mean():.4f}\t{len(w['t'])}\n")
    for r in rows:
        print(f"{d}: {r[0]:4s} dG_dec {r[1]:8.3f} +- {r[2]:.3f} kJ/mol")
    print(f"{d}: volume {vol:.2f} nm3 (state 0)")


if __name__ == "__main__":
    main()
