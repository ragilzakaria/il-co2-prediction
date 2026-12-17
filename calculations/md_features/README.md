# Step 4.4: MD features of the dataset liquids

Short MD runs of every liquid in the dataset whose ions CL&P covers with published charges and all bonded terms:
81 of the 110 ILs, 10,953 of the 12,026 data rows (91 %). The protocol is the one the step 4.4 convergence check
chose (`../md_forcefield/README.md`, "Step 4.4 short protocol"); the features become inputs of the Phase 5 model.

## Files

| File | What it is |
|---|---|
| `systems.tsv` | one row per liquid, most data rows first: CL&P ion files, ion pairs, starting density, charge set |
| `ions/*.xyz` | CL&P input files for the 15 ions the CL&P repository has no file for (see below) |
| `mdp/` | GROMACS settings for each stage (copies of the step 4.1 ones, shortened) and the Widom insertion |
| `submit.sh` | SLURM job: builds and runs the liquids one after another, queues its own follow-on job |
| `test_inputs.sh` | login-node check of every liquid's inputs at about 1,200 atoms (no MD) |
| `features.csv` | the features, one row per finished liquid (`scripts/extract_md_features.py`) |
| `features_vs_reference.csv` | the same, next to published densities and CO2 Henry constants where available |

`systems.tsv` and `ions/` are written by `scripts/make_md44_systems.py` (run from the repository root with the CL&P
checkout as argument).

## Force field and ion files

CL&P (`il.ff`; `des.ff` for cholinium), charges scaled by 0.8 (`ff = clp08`, as in step 4.1) until step 4.2 shows
whether the full charges (`clp10`) give better CO2 Henry constants; `make_md44_systems.py --ff clp10` rewrites the
table for full charges. CO2 is EPM2 (rigid C=O bonds, flexible angle, `../md_henry/co2_epm2.itp`) with Lorentz-Berthelot cross terms, as in
step 4.2.

27 ions use CL&P's own files (e.g. `c4c1im.zmat` for [BMIM]); the script checks that each file's elemental formula is
the ion's. The other 15 ([C5MIM], [C7MIM], [NMIM], [DMIM], [C5MPYR], [HMPYR], [C7MPYR], [OMPYR], [N4,1,1,1],
[N6,1,1,1], [N2,1,1,3], [N1,4,4,4], [deme], [P1,4,4,4], [NO3]) are written as `.xyz` files for fftool:
RDKit 3D structure, atom names = CL&P atom types from family rules (alkylimidazolium, alkylpyrrolidinium,
tetraalkylammonium with methoxyethyl, tetraalkylphosphonium with isobutyl, nitrate). The rules reproduce the atom
types of all 20 CL&P files of these families exactly (c1c1im to c12c1im, c4c4im, c4c1c1im, the pyrrolidiniums,
c2o1mpyr, N1111, N2222, N4444, P1111, P4444, P66614, P111i4), and every generated ion sums to +-1 e.

Note: in the dataset, [P1,4,4,4] is methyltri(isobutyl)phosphonium (its SMILES), typed like CL&P's P111i4.

## Protocol (per liquid, one Mahameru node, 64 ranks)

1. Packmol box of about 15,000 atoms (242-682 ion pairs) at 80 % of the estimated density; 10 CO2 inserted at random.
   The density estimate is the ions' van der Waals volume (RDKit) with a packing factor fitted to the measured
   densities of [BMIM][BF4], [PF6] and [Tf2N] (0.645; within 2 % for those three); the NPT stages relax it.
2. Energy minimisation; 0.2 ns NVT at 500 K; 1 ns NPT at 500 K; 1 ns cooling to 298.15 K; 1 ns NPT at 298.15 K.
3. 5 ns NPT production at 298.15 K, 1 bar, frames every 20 ps.
4. Widom insertion of an 11th CO2 into each of the 251 frames, 10^6 insertions per frame.
5. Analysis on the node: density and volume, centre-of-mass RDFs with coordination numbers (cation-anion,
   cation-cation, anion-anion, CO2-anion, CO2-cation), Bondi free volume (`gmx freevolume`, probe radius 0).

2 fs time step with h-bond constraints by default (`DT=0.001 sbatch submit.sh` for 1 fs): the step 4.4 check
(16 Dec, `../md_forcefield/checks44.sh`) found density, free volume and coordination numbers within 0.4 % of the 1 fs
run at twice the speed. About 1.6 h per liquid, about 5.5 days for all 81.

## Running

On Mahameru, in this folder (with `../md_forcefield/build.py` and `../md_henry/` next to it):

    bash test_inputs.sh          # login node, about 45 min; then check test/summary.txt and delete test/
    sbatch submit.sh             # every liquid; the job queues one follow-on job while liquids are left
    touch STOP                   # end the chain after the running job

The login node sometimes kills a Packmol run; `bash test_inputs.sh <name>` after deleting `test/<name>` repeats
one liquid. Checked 16 Dec: all 81 pass (every stage and the Widom insertion through grompp with only the Berendsen
warning of the three Berendsen stages, 10 CO2 inserted, charges +-0.8 e, selections right).

Each finished liquid has `<name>/results/` (small text files) and `results/done`. Copy the `results/` folders to the
same place here and run `python scripts/extract_md_features.py` from the repository root.

## Features (`features.csv`)

`rho` (g/cm3), `vm_nm3` (volume per ion pair), `ffv` (Bondi free volume), `cn_ca`, `cn_cc`, `cn_aa`, `cn_co2_a`,
`cn_co2_c` (coordination numbers at the first RDF minimum, with the minimum's position), `mu_ex` (CO2 excess chemical
potential, kJ/mol, with bootstrap SE `mu_se` and `top_frame_share`, the weight of the most favourable frame),
`u_tot`, `u_vdw`, `u_coul` (Boltzmann-weighted insertion energies), `H_bar` (CO2 Henry constant at 298.15 K).
