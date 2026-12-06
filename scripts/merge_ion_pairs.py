"""Merge the ion-pair rerun on the COSMO-phase structures (roadmap step 3.5 after step 3.2) into the step-3.5 results.

The first run (calculations/ion_pairs/results/results.tsv, 133 systems) used the original ion structures. Under
the structure choice C (lowest in the COSMO conductor, calculations/conformers_r2scan3c/selected_cosmo.tsv),
15 dataset ions changed, in 29 ion pairs and no anion-CO2 complex; those 29 were rerun from scratch with the
same pipeline (calculations/ion_pairs_cosmo/, jobs 577645 and 578539). Every QM feature uses structure set C,
so the current table takes the 29 from the rerun and the other 104 from the first run.

Output: calculations/ion_pairs/results/results_current.tsv    all 133 systems, column run = first | cosmo
        calculations/ion_pairs_cosmo/results/comparison.tsv   the 29: E_int first and rerun, and the change of
                                                              the complex's total energy (gas phase)

Run from the repository root:
    python scripts/merge_ion_pairs.py
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FIRST = ROOT / "calculations" / "ion_pairs" / "results"
RERUN = ROOT / "calculations" / "ion_pairs_cosmo" / "results"
HARTREE_KJ = 2625.4996


def main():
    first = pd.read_csv(FIRST / "results.tsv", sep="\t").set_index("system")
    rerun = pd.read_csv(RERUN / "results.tsv", sep="\t").set_index("system")
    pairs = [l.strip() for l in (ROOT / "calculations" / "ion_pairs_cosmo" / "pairs.txt").read_text().splitlines()
             if l.strip() and not l.startswith("#")]
    assert sorted(rerun.index) == sorted(pairs), "rerun is missing systems"
    assert rerun.index.isin(first.index).all() and (rerun.kind == "pair").all()

    cur = first.assign(run="first")
    cur.loc[rerun.index, rerun.columns] = rerun
    cur.loc[rerun.index, "run"] = "cosmo"
    cur.reset_index().to_csv(FIRST / "results_current.tsv", sep="\t", index=False)

    cmp_ = pd.DataFrame({"host": rerun.host, "guest": rerun.guest,
                         "E_int_first_kJmol": first.E_int_kJmol[rerun.index], "E_int_cosmo_kJmol": rerun.E_int_kJmol})
    cmp_["dE_int_kJmol"] = cmp_.E_int_cosmo_kJmol - cmp_.E_int_first_kJmol
    cmp_["dE_complex_kJmol"] = (rerun.E_complex_Eh - first.E_complex_Eh[rerun.index]) * HARTREE_KJ
    cmp_.sort_values("dE_int_kJmol").round(2).reset_index().to_csv(RERUN / "comparison.tsv", sep="\t", index=False)

    d = cmp_.dE_int_kJmol
    print(f"{len(cur)} systems ({(cur.run == 'cosmo').sum()} from the rerun) -> {FIRST / 'results_current.tsv'}")
    print(f"E_int change over the 29: mean {d.mean():+.1f}, median {d.median():+.1f}, mean |change| {d.abs().mean():.1f}, "
          f"range {d.min():+.1f} to {d.max():+.1f} kJ/mol; complex lower in total energy for "
          f"{(cmp_.dE_complex_kJmol < 0).sum()} of {len(cmp_)}")


if __name__ == "__main__":
    main()
