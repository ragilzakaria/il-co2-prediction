"""Check the anion-CO2 interaction energies (roadmap step 3.5) against published values.

Published (data/literature_reference/raw/indarto2012_anion_co2.csv): Indarto & Palgunadi 2012, Ionics 18, 143
(doi 10.1007/s11581-011-0606-7), MP2/6-311+G(d) binding energies of CO2 with [BF4], [PF6] (Table 1 and text;
[BF4] equal to Bhargava & Balasubramanian 2007), [Me2PO4] = our [DMPO4] and [Et2PO4] = our [DEPO4] (Table 2):
counterpoise-corrected complex energy minus the relaxed monomers, on MP2/6-311+G(d) geometries.

Our step-3.5 numbers are a different quantity: wB97X-D3/def2-TZVPD interaction energies, monomers frozen at the
complex geometry, no counterpoise. So on our r2SCAN-3c complex geometries this computes, for the four complexes,
  L1  wB97X-D3/def2-TZVPD (our level)      E_int, + counterpoise, + deformation = binding energy
  L2  MP2/6-311+G(d) (the published level)  the same, i.e. their quantity on our geometry
  L3  DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO    counterpoise-corrected E_int, as a referee between L1 and L2
Deformation: monomers at the complex geometry against the relaxed r2SCAN-3c structures (lowest gas-phase
conformer of step 3.2; CO2 from calculations/cosmors/CO2_r2scan3c.xyz), at the same level.

Run from the repository root (local ORCA, serial runs side by side):
    python scripts/check_anion_co2_reference.py inputs
    python scripts/check_anion_co2_reference.py run [--workers 8]
    python scripts/check_anion_co2_reference.py results   -> calculations/anion_co2_reference/comparison.csv
"""
import argparse
import os
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "calculations" / "anion_co2_reference"
GEOM = ROOT / "calculations" / "ion_pairs" / "results" / "geometries"
REOPT = ROOT / "calculations" / "conformers_r2scan3c" / "outputs"
CO2 = ROOT / "calculations" / "cosmors" / "CO2_r2scan3c.xyz"
LIT = ROOT / "data" / "literature_reference" / "raw" / "indarto2012_anion_co2.csv"
ORCA = os.path.expanduser(os.environ.get("ORCA", "~/orca_6_1_1/orca"))
WORK = Path(os.path.expanduser(os.environ.get("ORCA_WORK", "~/orca_runs"))) / "anion_co2_reference"
HARTREE_KCAL, KCAL_KJ = 627.509, 4.184

SYSTEMS = {"BF4": "BF4__CO2__b1", "PF6": "PF6__CO2__b1", "DMPO4": "DMPO4__CO2__d05", "DEPO4": "DEPO4__CO2__d16"}
LEVELS = {
    "L1": "! wB97X-D3 def2-TZVPD def2/J RIJCOSX TightSCF",
    "L2": "! MP2 6-311+G(d) TightSCF",
    "L3": "! DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C TightPNO TightSCF",
}
MAXCORE = 3000


def read_xyz(path):
    L = Path(path).read_text().splitlines()
    return [l.split()[:4] for l in L[2:2 + int(L[0])]]


def write(name, level, charge, atoms, ghosts=()):
    lines = [f"# {name}", LEVELS[level], f"%maxcore {MAXCORE}", f"* xyz {charge} 1"]
    lines += [f"{e:<3} {x} {y} {z}" for e, x, y, z in atoms]
    lines += [f"{e + ':':<3} {x} {y} {z}" for e, x, y, z in ghosts]  # ORCA ghost atom: basis functions only
    (DEST / "inputs" / f"{name}.inp").write_text("\n".join(lines + ["*"]) + "\n")


def cmd_inputs():
    (DEST / "inputs").mkdir(parents=True, exist_ok=True)
    co2_rel = read_xyz(CO2)
    n = 0
    for level in LEVELS:
        if level != "L3":
            write(f"CO2_relaxed__{level}", level, 0, co2_rel)
            n += 1
        for anion, geo in SYSTEMS.items():
            cx = read_xyz(GEOM / f"{geo}.xyz")
            a, b = cx[:-3], cx[-3:]
            assert [e for e, *_ in b] == ["C", "O", "O"], geo
            s = f"{anion}__{level}"
            jobs = [("complex", -1, cx, ()), ("anion_cp", -1, a, b), ("co2_cp", 0, b, a)]
            if level != "L3":
                jobs += [("anion_cx", -1, a, ()), ("co2_cx", 0, b, ()),
                         ("anion_relaxed", -1, read_xyz(REOPT / f"{anion}.best.xyz"), ())]
            for part, q, atoms, ghosts in jobs:
                write(f"{s}__{part}", level, q, atoms, ghosts)
                n += 1
    print(f"{n} inputs in {DEST.relative_to(ROOT)}/inputs")


def run_one(name):
    out = DEST / "outputs" / f"{name}.out"
    if out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(errors="ignore"):
        return f"{name} skipped (done)"
    d = WORK / name
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    shutil.copy(DEST / "inputs" / f"{name}.inp", d)
    with open(d / f"{name}.out", "w") as f:
        subprocess.run(f"ulimit -s 65520; '{ORCA}' {name}.inp", shell=True, cwd=d, stdout=f,
                       stderr=subprocess.STDOUT)
    shutil.copy(d / f"{name}.out", out)
    ok = "ORCA TERMINATED NORMALLY" in out.read_text(errors="ignore")
    if ok:
        shutil.rmtree(d, ignore_errors=True)
    return f"{name} {'done' if ok else 'FAILED'}"


def cmd_run(workers):
    (DEST / "outputs").mkdir(exist_ok=True)
    names = sorted(p.stem for p in (DEST / "inputs").glob("*.inp"))
    names.sort(key=lambda n: (not n.split("__")[1:2] == ["L3"], "DEPO4" not in n))  # slow ones first
    with ThreadPoolExecutor(workers) as ex:
        for msg in ex.map(run_one, names):
            print(msg, flush=True)


def energy(name):
    f = DEST / "outputs" / f"{name}.out"
    t = f.read_text(errors="ignore") if f.exists() else ""
    if "ORCA TERMINATED NORMALLY" not in t:
        return float("nan")  # e.g. DEPO4__L3__complex: DLPNO-CCSD(T) not finished in job 577653's 12 h
    return float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t)[-1])


def cmd_results():
    lit = pd.read_csv(LIT).set_index("anion")
    ours = pd.read_csv(ROOT / "calculations" / "ion_pairs" / "results" / "results.tsv", sep="\t")
    ours = ours.set_index("system").E_int_kJmol
    rows = []
    for anion in SYSTEMS:
        r = {"anion": f"[{anion}]", "step35_E_int_kJmol": ours[f"{anion}__CO2"]}
        for level in LEVELS:
            s = f"{anion}__{level}"
            E = lambda p: energy(f"{s}__{p}")  # noqa: E731
            r[f"{level}_E_int_CP"] = (E("complex") - E("anion_cp") - E("co2_cp")) * HARTREE_KCAL * KCAL_KJ
            if level != "L3":
                r[f"{level}_E_int"] = (E("complex") - E("anion_cx") - E("co2_cx")) * HARTREE_KCAL * KCAL_KJ
                r[f"{level}_deformation"] = ((E("anion_cx") - E("anion_relaxed"))
                                             + (E("co2_cx") - energy(f"CO2_relaxed__{level}"))) * HARTREE_KCAL * KCAL_KJ
                r[f"{level}_binding_CP"] = r[f"{level}_E_int_CP"] + r[f"{level}_deformation"]
        r["published_MP2_binding_kJmol"] = lit.loc[f"[{anion}]", "E_binding_kcalmol"] * KCAL_KJ
        rows.append(r)
    t = pd.DataFrame(rows).set_index("anion")
    t.round(2).to_csv(DEST / "comparison.csv")
    pd.set_option("display.width", 220)
    print("kJ/mol; E_int: monomers at the complex geometry; CP: counterpoise; binding: + deformation (relaxed monomers)")
    print(t.round(1).T.to_string())
    d = t.L2_binding_CP - t.published_MP2_binding_kJmol
    print(f"\nMP2/6-311+G(d) binding on our geometry minus published: {d.round(1).to_dict()} (mean {d.mean():+.1f})")
    d = t.L1_E_int_CP - t.L3_E_int_CP
    print(f"wB97X-D3 minus DLPNO-CCSD(T), counterpoise E_int: {d.round(1).to_dict()} (MAD {d.abs().mean():.1f}, NaN skipped)")
    d = t.L2_E_int_CP - t.L3_E_int_CP
    print(f"MP2/6-311+G(d) minus DLPNO-CCSD(T), counterpoise E_int: {d.round(1).to_dict()} (MAD {d.abs().mean():.1f})")
    print(f"check: L1 E_int reproduces step 3.5 to {(t.L1_E_int - t.step35_E_int_kJmol).abs().max():.2f} kJ/mol")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["inputs", "run", "results"])
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    {"inputs": cmd_inputs, "run": lambda: cmd_run(a.workers), "results": cmd_results}[a.step]()
