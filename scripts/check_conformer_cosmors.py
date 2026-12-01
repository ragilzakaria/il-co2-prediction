"""Which conformer should the COSMO-RS features use? Check against published CO2 Henry constants.

Roadmap step 3.2 found lower gas-phase (r2SCAN-3c) conformers for 66 ions, but for long chains the gas-phase
minimum is folded (oleyl_mMIM end-to-end 18.3 -> 8.9 A): intramolecular dispersion, which in the liquid is
replaced by contact with neighbours. Three choices of one structure per ion go through the same openCOSMO-RS
[C+A] Henry-constant calculation as scripts/cosmors_henry.py:

  A  current     the structures used so far (calculations/ions/<ion>.out; COSMO files of step 3.4)
  B  gas         lowest r2SCAN-3c energy in the gas phase (step 3.2, outputs/<ion>.best.xyz)
  C  cosmo       lowest BP86/def2-TZVPD energy in the COSMO conductor among the same re-optimised
                 candidates (the usual COSMO-RS convention, as in COSMOconf; BP86 has no dispersion
                 term, so folding is not rewarded and the polar groups are judged screened)

Judged against experiment: Palomar et al. 2011 (18 ILs, data/literature_reference/raw/palomar2011_cosmors.csv,
with their COSMOtherm values for scale) and the apparent Henry constants P/x of the curated dataset (points up
to 1 MPa at 293-303 K). The structure choice only matters through the ions whose candidates differ.

Steps (run from the repository root):
    python scripts/check_conformer_cosmors.py cosmo        ORCA COSMO step for every converged candidate
                                                           (laptop) -> calculations/cosmors/cosmo_conf/
    python scripts/check_conformer_cosmors.py prepare      openCOSMORS inputs -> calculations/cosmors/rs_conf/<A|B|C>/
    (Mahameru login node: openCOSMORS on every input, see calculations/cosmors/run_rs.sh)
    python scripts/check_conformer_cosmors.py results      -> calculations/cosmors/conformer_check_*.csv
    python scripts/check_conformer_cosmors.py adopt        make C the structure set (selected_cosmo.tsv, cosmo/)
"""
import argparse
import json
import math
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cosmors_henry as ch  # noqa: E402

ROOT = ch.ROOT
REOPT = ROOT / "calculations" / "conformers_r2scan3c"
CONF = ch.DEST / "cosmo_conf"
RSC = ch.DEST / "rs_conf"
VARIANTS = {"A": "current", "B": "gas-phase lowest (r2SCAN-3c)", "C": "COSMO-phase lowest (BP86)"}


def ions_needed():
    return sorted({x for k in ch.systems() for x in k})


def converged_candidates(ion):
    out = []
    for f in sorted(REOPT.glob(f"outputs/{ion}__c*.out")):
        t = f.read_text(errors="ignore")
        if "ORCA TERMINATED NORMALLY" in t and "THE OPTIMIZATION HAS CONVERGED" in t:
            out.append(f.stem.split("__")[-1])
    return out


def read_xyz(path):
    L = Path(path).read_text().splitlines()
    return [l.split()[:4] for l in L[2:2 + int(L[0])]]


def cmd_cosmo():
    man = pd.read_csv(ch.MANIFEST).set_index("file")
    ch.COSMO = CONF  # run_cosmo writes to ch.COSMO
    jobs = []
    for ion in ions_needed():
        for tag in converged_candidates(ion):
            name = f"{ion}__{tag}"
            if not (CONF / f"{name}.orcacosmo").exists():
                jobs.append((name, int(man.loc[ion, "charge"]), read_xyz(REOPT / "outputs" / f"{name}.xyz")))
    jobs.sort(key=lambda j: -len(j[2]))  # largest first
    print(f"{len(jobs)} COSMO runs", flush=True)
    with ThreadPoolExecutor(max_workers=os.cpu_count()) as ex:
        for msg in ex.map(lambda j: ch.run_cosmo(*j), jobs):
            print(msg, flush=True)


def cosmo_energy(path):
    return float(re.search(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", Path(path).read_text()).group(1))


def choice():
    """Per ion: the candidate picked by B and by C, and the energies behind it."""
    sel = pd.read_csv(REOPT / "selected.tsv", sep="\t").set_index("ion")
    rows = []
    for ion in ions_needed():
        tags = [t for t in converged_candidates(ion) if (CONF / f"{ion}__{t}.orcacosmo").exists()]
        e = {t: cosmo_energy(CONF / f"{ion}__{t}.orcacosmo") for t in tags}
        c = min(e, key=e.get)
        b = sel.loc[ion, "best"]
        rows.append(dict(ion=ion, n=len(tags), B=b, C=c,
                         B_minus_c0_gas_kcal=sel.loc[ion, "best_minus_c0_kcal"],
                         C_minus_c0_cosmo_kcal=round((e[c] - e["c0"]) * ch.HARTREE_KCAL, 2) if "c0" in e else np.nan,
                         B_minus_C_cosmo_kcal=round((e[b] - e[c]) * ch.HARTREE_KCAL, 2) if b in e else np.nan))
    return pd.DataFrame(rows).set_index("ion")


def cosmo_file(variant, ion, ch_tab):
    if variant == "A":
        return ch.COSMO / f"{ion}.orcacosmo"
    return CONF / f"{ion}__{ch_tab.loc[ion, variant]}.orcacosmo"


def cmd_prepare():
    tab = choice()
    tab.to_csv(ch.DEST / "conformer_check_choice.csv")
    co2 = (ch.COSMO / "CO2.orcacosmo").read_text()
    e_gas = float((ch.COSMO / "CO2.egas").read_text())
    for v in VARIANTS:
        d = RSC / v
        d.mkdir(parents=True, exist_ok=True)
        (d / "CO2.orcacosmo").write_text(co2)
        rows = []
        for (cat, an), temps in ch.systems().items():
            name = f"{cat}__{an}"
            mc, ma = (ch.read_cosmo(cosmo_file(v, i, tab)) for i in (cat, an))
            ch.merge(mc, ma, d / f"{name}.orcacosmo", name)
            vm = ch.qspr_volume(ch.read_cosmo(d / f"{name}.orcacosmo"))
            j = dict(ch.PARAMS)
            j["dGsolv_numberOfAtomsInRing"] = [0, 0]
            j["dGsolv_E_gas"] = [e_gas, 0.0]
            j["componentPaths"] = ["CO2.orcacosmo", f"{name}.orcacosmo"]
            j["calculations"] = [{"concentrations": [[0.0, 1.0]] * len(temps), "temperatures": temps,
                                  "reference_state_types": [4] * len(temps), "component_indices": [0, 1]}]
            (d / f"{name}.json").write_text(json.dumps(j, indent=1))
            rows.append(dict(system=name, cation=cat, anion=an, Vm_cm3mol=round(vm, 2),
                             temperatures=" ".join("%.2f" % t for t in temps)))
        pd.DataFrame(rows).to_csv(d / "systems.csv", index=False)
    print(f"{len(rows)} systems x {len(VARIANTS)} variants in {RSC.relative_to(ROOT)}")
    print("ions where B and C differ from A's structure:",
          (tab.B != "c0").sum(), "(B),", (tab.C != "c0").sum(), "(C); B and C pick the same candidate for",
          (tab.B == tab.C).sum(), "of", len(tab))


def henry(v):
    rows = []
    for s in pd.read_csv(RSC / v / "systems.csv").itertuples():
        dg = json.loads((RSC / v / f"{s.system}_out.json").read_text())["dGsolv"][0]
        for T, row in zip([float(t) for t in s.temperatures.split()], dg):
            RT = ch.R * T
            rows.append(dict(system=s.system, T_K=round(T, 2), Vm=s.Vm_cm3mol,
                             KH=RT / (s.Vm_cm3mol * 1e-6) * math.exp(row[0] * 4184 / RT) / 1e6))
    return pd.DataFrame(rows)


def stats(model, exp):
    lr = np.log(model / exp)
    from scipy.stats import spearmanr
    return dict(n=len(lr), mean_ratio=math.exp(lr.mean()), sd_ln_ratio=lr.std(),
                rmse_ln_after_scale=float(np.sqrt(((lr - lr.mean()) ** 2).mean())),
                spearman=spearmanr(model, exp)[0])


def cmd_results():
    from check_validation import TARGET
    man = pd.read_csv(ch.MANIFEST).set_index("ion_abbreviation").file
    tab = pd.read_csv(ch.DEST / "conformer_check_choice.csv").set_index("ion")
    H = {v: henry(v) for v in VARIANTS}

    p = pd.read_csv(ch.PALOMAR).dropna(subset=["KH_CO2_exp_MPa"])
    p["system"] = [man[c] + "__" + man[a] for c, a in zip(p.cation, p.anion)]
    p["T_K"] = p.T_K.round(2)
    for v in VARIANTS:
        p = p.merge(H[v].rename(columns={"KH": f"KH_{v}", "Vm": f"Vm_{v}"}), on=["system", "T_K"])
    p.round(4).to_csv(ch.DEST / "conformer_check_palomar.csv", index=False)

    x = pd.read_csv(ch.DATASET)
    x = x[(x.Pressure_kPa > 0) & (x.Pressure_kPa <= 1000) & (x[TARGET] > 0)
          & ((x.Temperature_K - 298.15).abs() <= 5)].copy()
    x["system"] = [man[c] + "__" + man[a] for c, a in zip(x.cation, x.anion)]
    x["KH_app"] = x.Pressure_kPa / 1000 / x[TARGET]
    per = x.groupby("system").agg(n_points=("KH_app", "size"), KH_app_median=("KH_app", "median"))
    per = per[per.n_points >= 5]
    for v in VARIANTS:
        per[f"KH_{v}"] = H[v][H[v].T_K == 298.15].set_index("system").KH.reindex(per.index)
    per.round(4).to_csv(ch.DEST / "conformer_check_dataset.csv")

    def changed(systems, v):
        return [s for s in systems if any(tab.loc[i, v] != "c0" for i in s.split("__"))]

    out = []
    for ref, d, e in (("Palomar 2011 exp", p, "KH_CO2_exp_MPa"), ("dataset P/x", per.reset_index(), "KH_app_median")):
        for v in VARIANTS:
            out.append(dict(reference=ref, variant=f"{v} {VARIANTS[v]}", **stats(d[f"KH_{v}"], d[e])))
    pc = p["KH_COSMO-RS_[C+A]GAS_MPa"]
    out.append(dict(reference="Palomar 2011 exp", variant="COSMOtherm [C+A] (Palomar)",
                    **stats(pc, p.KH_CO2_exp_MPa)))
    s = pd.DataFrame(out)
    s.round(4).to_csv(ch.DEST / "conformer_check_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(s.round(3).to_string(index=False))

    print("\nPalomar ILs (MPa):")
    print(p[["cation", "anion", "KH_CO2_exp_MPa", "KH_COSMO-RS_[C+A]GAS_MPa", "KH_A", "KH_B", "KH_C"]]
          .round(2).to_string(index=False))
    print("\n[Cn MIM][Tf2N] series, K_H / K_H([EMIM]): ")
    t = p[p.anion == "[Tf2N]"].set_index("cation")
    for col in ("KH_CO2_exp_MPa", "KH_COSMO-RS_[C+A]GAS_MPa", "KH_A", "KH_B", "KH_C"):
        print(f"  {col:28s}", " ".join(f"{c}:{t.loc[c, col] / t.loc['[EMIM]', col]:.2f}"
                                       for c in ["[BMIM]", "[HMIM]", "[C7MIM]", "[OMIM]", "[DMIM]"]))
    for v in "BC":
        ch_sys = changed(per.index, v)
        sub = per.loc[ch_sys]
        lr0, lr1 = np.log(sub.KH_A / sub.KH_app_median), np.log(sub[f"KH_{v}"] / sub.KH_app_median)
        print(f"\ndataset ILs whose structure changes under {v}: {len(sub)}; "
              f"ln(model/exp) mean {lr0.mean():+.2f} -> {lr1.mean():+.2f}, "
              f"spread around own mean {lr0.std():.2f} -> {lr1.std():.2f}")
    print("\ncandidate choice (ions where B or C is not c0):")
    print(tab[(tab.B != "c0") | (tab.C != "c0")].to_string())


def cmd_adopt():
    """Make choice C the structure set of the COSMO-RS features (decided 1 Dec 2026):
    calculations/conformers_r2scan3c/selected_cosmo.tsv (ion -> candidate and xyz file, read by
    make_ion_singlepoints.py and make_ion_pairs.py with --geometries cosmo), and the chosen COSMO files
    copied to calculations/cosmors/cosmo/<ion>.orcacosmo/.egas, where cosmors_henry.py prepare and
    cosmors_sigma_moments.py read them (the old ones stay in git history)."""
    import shutil
    tab = choice()
    rows = []
    for ion, r in tab.iterrows():
        src = CONF / f"{ion}__{r.C}"
        for ext in (".orcacosmo", ".egas"):
            shutil.copyfile(f"{src}{ext}", ch.COSMO / f"{ion}{ext}")
        rows.append(dict(ion=ion, candidate=r.C, xyz=f"outputs/{ion}__{r.C}.xyz",
                         E_cosmo_minus_c0_kcal=r.C_minus_c0_cosmo_kcal, gas_choice=r.B))
    pd.DataFrame(rows).to_csv(REOPT / "selected_cosmo.tsv", sep="\t", index=False)
    print(f"{len(rows)} ions -> {(REOPT / 'selected_cosmo.tsv').relative_to(ROOT)}; COSMO files copied to "
          f"{ch.COSMO.relative_to(ROOT)}; {sum(t != 'c0' for t in tab.C)} not c0, "
          f"{(tab.C_minus_c0_cosmo_kcal < -1).sum()} more than 1 kcal/mol below c0 in the conductor")


if __name__ == "__main__":
    ch.HARTREE_KCAL = 627.509
    sys.path.insert(0, str(ROOT / "scripts"))
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["cosmo", "prepare", "results", "adopt"])
    a = ap.parse_args()
    {"cosmo": cmd_cosmo, "prepare": cmd_prepare, "results": cmd_results, "adopt": cmd_adopt}[a.step]()
