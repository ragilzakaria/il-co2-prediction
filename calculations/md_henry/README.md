# Step 4.2: CO₂ Henry constants from MD

Henry constant of CO₂ at 298.15 K in [BMIM][BF4], [BMIM][PF6] and [BMIM][Tf2N] with the force field of step 4.1
(CL&P, charges scaled to ±0.8 e), from the free energy of switching one CO₂ molecule off in the liquid. Checked against
the experimental Henry constants at 25 °C of Anthony et al. 2005 and Cadena et al. 2004
(`data/literature_reference/raw/exp_henry_co2.csv`: 59.0, 53.4 and 33.0 bar) and, for [BMIM][Tf2N], the MD value of
Kerlé et al. 2017 (28 ± 3 bar at 300 K; their own force field and Widom insertion).

**Fourth system, `bmim_tf2n_q1`** (added 15 Dec): [BMIM][Tf2N] with the same CL&P but full charges (±1 e). Kerlé et al.
used the KPL force field (Köddermann, Paschek & Ludwig 2007): CL&P with full charges and refined Lennard-Jones
parameters, which are not openly available, so full-charge CL&P is the closest open stand-in. This system runs first. It
shows how much the 0.8 charge scaling moves the Henry constant, and gives a loose check against Kerlé's number: their
Table 3 gives μ_ex = −2.79 kJ/mol at 298 K, which with our formula and the experimental density is 27.5 bar at 298 K.
An exact reproduction would need the KPL parameters (ChemPhysChem 8, 2464).

**16–17 Dec: crash and fix.** The first runs (jobs 583213, 583397) stopped 12 minutes into the λ windows, both times:
`There are 2 perturbed, excluded non-bonded pair interactions beyond the pair-list cut-off` (GROMACS 2023.3), in a
window where the CO₂ is (nearly) switched off and moves almost freely (λ 19 or 20). One crashing window stops all 21.
Tests on 17 Dec, the two windows rerun for 300–400 ps (the last three variants in `fep_test2.sh`; crashes came after 10–60 ps):

| Variant | Result |
|---|---|
| 3 ranks per window, domain decomposition (as first run) | crash, twice |
| 1 rank × 3 threads per window, no domain decomposition | crash (λ 19) |
| `couple-intramol = yes` | crash |
| cut-off Lennard-Jones instead of LJ-PME | crash (after 10 ps) |
| CO₂ as 3 real atoms, no virtual sites | runs (300 ps, λ 19 and 20) |

So the virtual-site construction of the rigid CO₂ was the problem, and the CO₂ is now three real atoms (below). The
same tests showed that Intel MPI (the GROMACS module's MPI) pins all threads of a window onto one CPU, shared with other
users' jobs on the node; the windows are now launched without pinning (`fep_launch.sh`, which the job reads when it
starts, so it can be changed while the job is queued). Job 583571 restarts from the CO₂ insertion of `bmim_tf2n_q1`;
the old CO₂-stage files are in `bmim_tf2n_q1/old_vsite_co2/` on Mahameru.

Submit order:
`sbatch --dependency=afterany:<last md41 job> submit.sh bmim_tf2n_q1 bmim_tf2n bmim_bf4 bmim_pf6`, then resubmit with
the same names after each time-out (finished systems are skipped). The full-charge box was built and checked on 15 Dec
(charges ±1.000; grompp of the minimisation and of λ states 0 and 20 with one inserted CO₂; a zero-step λ run). Inputs checked on the
login node on 9 Dec (grompp of every stage, and a zero-step run of a λ window: the virtual-site CO₂, the
Lorentz–Berthelot cross terms and free-energy perturbation with LJ-PME all work; the LJ-PME mesh energy changes
between the coupled and decoupled states, so the long-range dispersion is perturbed too).

## Method

- **Liquid**: 200 ion pairs per box (`systems.tsv`), built and equilibrated as in step 4.1
  (`../md_forcefield/build.py` with `MD_DIR`, the step 4.1 mdp files up to the 5 ns NPT equilibration).
- **CO₂**: EPM2 (Harris & Yung 1995), parameters as in Table 1 of Kerlé et al. 2017 (`co2_epm2.itp`). Three real
  atoms: both C=O bonds constrained (0.1149 nm), the O–C–O angle flexible with the EPM2 bending constant
  (1236 kJ/mol/rad², as Harris & Yung defined it; Kerlé et al. used it fully rigid). Until 17 Dec it was fully rigid,
  as two mass sites with C and O as virtual sites, which crashed the free-energy runs (above). CO₂–ion Lennard-Jones
  cross terms by Lorentz–Berthelot, the rule EPM2 was fitted with (`make_top.py`; direct space only, the LJ-PME mesh
  mixes geometrically as in step 4.1). Step 4.4 uses the same files.
- **Insertion**: one CO₂ by `gmx insert-molecules` into the equilibrated box, energy minimisation, 0.5 ns NPT.
- **Decoupling** (`mdp/fep.mdp`): 21 λ states, charges off first (λ_coul 0, 0.25, 0.5, 0.75, 1), then Lennard-Jones
  with soft-core (α 0.5, power 1, σ 0.3; 16 λ_vdw states, denser near the end); only CO₂–liquid interactions change
  (`couple-intramol = no`). Each window 6 ns NPT (stochastic dynamics, C-rescale, 1 bar), the first 1 ns discarded;
  all 21 windows run side by side (`mdrun -multidir`, 1 rank × 3 OpenMP threads each, unpinned; `fep_launch.sh`).
- **Free energy**: `fe_analysis.py` (numpy): TI (trapezoid), BAR (neighbouring states) and MBAR (all states), errors
  over 5 time blocks; `gmx bar` as an independent check. Tested on a harmonic toy model with a known answer
  (exact 4.216 kJ/mol: MBAR 4.220, BAR 4.230, TI 4.310, the trapezoid error).
- **Henry constant** (mole fraction per ion pair, as Kerlé et al.): K_H = ρ_ip k_B T exp(β μ_ex), μ_ex = −ΔG_dec,
  ρ_ip from the mean box volume. `scripts/analyze_md_henry.py` writes `results.tsv`.

Cost: about 5 h of equilibration per liquid (measured for `bmim_tf2n_q1`), then 21 windows × 6 ns; at the 11–12.5
ns/day per window measured on 17 Dec (1 rank × 3 threads, unpinned; 3 ranks with domain decomposition and Intel MPI
pinning gave about 7) about 13 h, so one 23 h job per liquid, about 3 days of run time for the four plus queue waits.

## Files

- `systems.tsv`; `co2_epm2.itp`, `co2.gro`; `make_top.py`; `mdp/npt_co2.mdp`, `mdp/fep.mdp`
- `submit.sh`: the whole chain on Mahameru, resumable (submit again after a time-out); `fep_launch.sh`: how the λ
  windows are launched (read when the job starts)
- `fep_test2.sh`: the 17 Dec crash test (λ 19 and 20 in three variants)
- `fe_analysis.py`: TI, BAR, MBAR per system, run at the end of `submit.sh`
- `<system>/results/`: `fe_summary.tsv`, `fe_windows.tsv`, `bar.log`, volume; copied back from Mahameru
