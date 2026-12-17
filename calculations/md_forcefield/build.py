"""Roadmap step 4.1: build the starting boxes and GROMACS topologies of the benchmark liquids (systems.tsv).

Force fields (charges scaled to +-0.8 e unless stated):
  opls08  0.8*OPLS-2009IL of Doherty et al. 2017 (github.com/orlandoacevedo/IL, folder 0.8*2009IL): the force field
          behind the published simulated densities and viscosities, so this system checks our MD protocol
  clp08   CL&P (github.com/paduagroup/clandp, il.ff) built with fftool (github.com/paduagroup/fftool), charges
          multiplied by 0.8 here; the force field for the dataset liquids (steps 4.3-4.4)
  clp10   the same CL&P with full charges (+-1 e), for step 4.2: Kerle et al. 2017, the CO2 Henry-constant reference,
          used a full-charge CL&P refinement (Koddermann et al. 2007), so this shows the effect of the 0.8 scaling

Ion columns name a CL&P molecule file: "c4c1im" means c4c1im.zmat; a name with an extension (CCN3.xyz) is used as is.
Files are taken from <MD_DIR>/ions/ if there (step 4.4 writes generated ones there), else from the CL&P checkout;
the force-field file each one names (il.ff, des.ff for cholinium, or step 4.4's il_ext.ff) is copied next to it,
from <MD_DIR>/ions/ if there. The density column is
rho_exp_gcm3 or, where no measured value is at hand, rho_est_gcm3 (step 4.4).

Each system gets <name>/conf.pdb (Packmol, n_pairs ion pairs at 80 % of that density), <name>/topol.top
(with its .itp files next to it) and <name>/box_nm.txt. Runs on Mahameru, needs Python with numpy (fftool) and Packmol:
    module load gcc/12.2.0 earth/miniconda3/25.9.1-3 nuclear/packmol/20.14.4
    python3 build.py [name ...]          (default: every system in systems.tsv; existing folders are skipped)
    MD_DIR=<folder> python3 build.py     reads <folder>/systems.tsv and builds there instead (used by ../md_henry)
Force-field checkouts: $FFDIR (default ~/software/forcefields), versions in forcefields.txt.
"""
import csv
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HERE = os.environ.get("MD_DIR") or HERE  # step 4.2 (../md_henry) builds its own systems.tsv with this script
FFDIR = os.path.expanduser(os.environ.get("FFDIR", "~/software/forcefields"))
NA = 6.02214076e23
START_FRACTION = 0.8  # Packmol packs at 80 % of the experimental density; the NPT stages compress the box
SCALE = 0.8
OPLS_DIR = os.path.join(FFDIR, "IL", "0.8*2009IL", "ITP")
OPLS_PDB = os.path.join(FFDIR, "IL", "PDB")


def box_angstrom(n, M, rho):
    """Cubic box edge (A) holding n ion pairs of molar mass M (g/mol) at START_FRACTION * rho (g/cm3)."""
    v_cm3 = n * M / NA / (START_FRACTION * rho)
    return (v_cm3 * 1e24) ** (1 / 3)


def run(cmd, **kw):
    print("  $", cmd if isinstance(cmd, str) else " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, **kw)


def packmol(d, output):
    """Run Packmol on d/pack.inp. Exit status 173 means it stopped before every distance met the tolerance; it then
    writes its best box to <output>_FORCED, which is kept (with a warning): the energy minimisation and the 500 K
    stages remove the few close contacts."""
    print("  $ packmol < pack.inp", flush=True)
    with open(os.path.join(d, "pack.inp")) as fi, open(os.path.join(d, "packmol.log"), "w") as fo:
        rc = subprocess.run(["packmol"], cwd=d, stdin=fi, stdout=fo).returncode
    forced = os.path.join(d, output + "_FORCED")
    if rc == 173 and os.path.exists(forced):
        shutil.copy(forced, os.path.join(d, output))
        print(f"  warning: Packmol did not reach the tolerance; its best box ({output}_FORCED) is used")
    elif rc != 0:
        raise RuntimeError(f"packmol failed (exit status {rc}), see {d}/packmol.log")


def scale_top(src, dst, factor):
    """Multiply every charge in the [ atoms ] and [ atomtypes ] sections of an fftool .top by factor; check that each
    molecule ends up with an integer multiple of factor."""
    out, section, mol, qsum = [], None, None, {}
    for line in open(src):
        s = line.strip()
        m = re.match(r"\[\s*(\w+)\s*\]", s)
        if m:
            section = m.group(1)
        elif s and not s.startswith(";"):
            f = line.split()
            if section == "moleculetype":
                mol = f[0]
            elif section == "atoms":
                q = float(f[6]) * factor
                qsum[mol] = qsum.get(mol, 0.0) + q
                f[6] = f"{q:.6f}"
                line = "  ".join(f) + "\n"
            elif section == "atomtypes":
                f[3] = f"{float(f[3]) * factor:.6f}"
                line = "  ".join(f) + "\n"
        out.append(line)
    for mol, q in qsum.items():
        assert abs(abs(q) - factor) < 1e-4, f"{mol}: charge {q:.5f} after scaling"
    open(dst, "w").writelines(out)
    return qsum


def ion_file(name, d):
    """Copy the CL&P molecule file of an ion (and the force-field file it names) into d; return its file name."""
    f = name if os.path.splitext(name)[1] else f"{name}.zmat"
    local = os.path.join(HERE, "ions", f)
    shutil.copy(local if os.path.exists(local) else os.path.join(FFDIR, "clandp", f), d)
    lines = [l.strip() for l in open(os.path.join(d, f)) if l.strip()]
    ff = lines[1].split()[-1] if f.endswith(".xyz") else lines[-1]
    local_ff = os.path.join(HERE, "ions", ff)  # e.g. il_ext.ff (il.ff + clp_ext.ff, step 4.4)
    shutil.copy(local_ff if os.path.exists(local_ff) else os.path.join(FFDIR, "clandp", ff), d)
    return f


def build_clp(row, d, L, scale=SCALE):
    n = int(row["n_pairs"])
    cat, an = ion_file(row["cation"], d), ion_file(row["anion"], d)
    fftool = [sys.executable, os.path.join(FFDIR, "fftool", "fftool"), str(n), cat, str(n), an,
              "--box", f"{L:.3f}"]
    run(fftool, cwd=d)
    packmol(d, "simbox.xyz")
    run(fftool + ["--gmx"], cwd=d)
    q = scale_top(os.path.join(d, "field.top"), os.path.join(d, "topol.top"), scale)
    os.rename(os.path.join(d, "config.pdb"), os.path.join(d, "conf.pdb"))
    os.remove(os.path.join(d, "run.mdp"))  # fftool's example run file; ours are in mdp/
    print(f"  charges after scaling: {q}")


def build_opls(row, d, L):
    n, cat, an = int(row["n_pairs"]), row["cation"], row["anion"]
    names = {}
    for ion in (cat, an):
        for kind in ("atomtypes_", ""):
            shutil.copy(os.path.join(OPLS_DIR, f"{ion}_{kind}scale0.8.itp"), d)
        shutil.copy(os.path.join(OPLS_PDB, f"{ion}.pdb"), d)
        itp = open(os.path.join(d, f"{ion}_scale0.8.itp")).read()
        names[ion] = re.search(r"\[\s*moleculetype\s*\][^\n]*\n(?:\s*;[^\n]*\n)*\s*(\S+)", itp).group(1)
    pack = [f"tolerance 2.5\nfiletype pdb\noutput conf.pdb\nseed 1\n"]
    for ion in (cat, an):
        pack.append(f"\nstructure {ion}.pdb\n  number {n}\n  inside cube 1.0 1.0 1.0 {L - 2.0:.3f}\nend structure\n")
    open(os.path.join(d, "pack.inp"), "w").write("".join(pack))
    packmol(d, "conf.pdb")
    top = ["; 0.8*OPLS-2009IL (Doherty et al. 2017), files from github.com/orlandoacevedo/IL\n",
           "#define _FF_OPLS\n#define _FF_OPLSAA\n\n[ defaults ]\n; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ\n",
           "1 3 yes 0.5 0.5\n\n"]
    top += [f'#include "{ion}_atomtypes_scale0.8.itp"\n' for ion in (cat, an)]
    top += [f'#include "{ion}_scale0.8.itp"\n' for ion in (cat, an)]
    top += [f"\n[ system ]\n{row['name']}\n\n[ molecules ]\n{names[cat]} {n}\n{names[an]} {n}\n"]
    open(os.path.join(d, "topol.top"), "w").writelines(top)


def main():
    rows = list(csv.DictReader(open(os.path.join(HERE, "systems.tsv")), delimiter="\t"))
    want = sys.argv[1:] or [r["name"] for r in rows]
    for row in rows:
        if row["name"] not in want:
            continue
        d = os.path.join(HERE, row["name"])
        if os.path.exists(os.path.join(d, "topol.top")):
            print(f"{row['name']}: already built, skipped")
            continue
        os.makedirs(d, exist_ok=True)
        L = box_angstrom(int(row["n_pairs"]), float(row["M_gmol"]), float(row.get("rho_exp_gcm3") or row["rho_est_gcm3"]))
        print(f"{row['name']}: {row['ff']}, box {L:.2f} A", flush=True)
        builders = {"clp08": build_clp, "clp10": lambda *a: build_clp(*a, scale=1.0), "opls08": build_opls}
        builders[row["ff"]](row, d, L)
        open(os.path.join(d, "box_nm.txt"), "w").write(f"{L / 10:.4f}\n")


if __name__ == "__main__":
    main()
