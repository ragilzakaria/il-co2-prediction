# Step 4.4: MD features of the dataset liquids

Short MD runs of every liquid in the dataset whose ions CL&P covers: 105 of the 110 ILs, 11,798 of the 12,026 data
rows (98 %). 81 of them use CL&P's published charges and bonded terms as they are; the other 24 have ions built
from published CL&P and OPLS-AA fragments, with the few terms il.ff lacks added (`clp_ext.ff`, 17 Dec; see "Ions
built from fragments" below). The 5 left out need new parameters: [EMIM][TCB], [HMIM][TCB], [S222][Tf2N],
[BMIM][methide], [BMIM][HSO4] (228 rows, 1.9 %; `../md_forcefield/README.md`). The protocol is the one the step 4.4 convergence check
chose (`../md_forcefield/README.md`, "Step 4.4 short protocol"); the features become inputs of the Phase 5 model.

## Files

| File | What it is |
|---|---|
| `systems.tsv` | one row per liquid, most data rows first: CL&P ion files, ion pairs, starting density, charge set |
| `ions/*.xyz` | CL&P input files for the 31 ions the CL&P repository has no file for (see below) |
| `clp_ext.ff` | the terms and atom types added to il.ff for the ions built from fragments, each with its source |
| `ions/il_ext.ff` | il.ff followed by `clp_ext.ff` (written by the script; the ions built from fragments name it) |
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
[P2,4,4,4] (typed by the same rules) is in the table only since 17 Dec, with [DEPO4].

## Ions built from fragments (17 Dec)

15 ions are typed by `type_extended()` and written with `il_ext.ff` (il.ff + `clp_ext.ff`), or CL&P's `des.ff` for
[thma]. The typing rules reproduce the atom types of CL&P's own c2OHc1im, c4pyri, c2py, c3c1pyrr, c2o1mpyr,
cholinium and c2SO4 files exactly. Charges follow CL&P's own construction, so each ion sums to +-1 e: on a cationic
N, the N-CH2 group carries +0.09 e (N-CH3 +0.22 e) and the rest of the substituent +0.13 e, put on its second
carbon (as in CL&P's alkyl, ether and hydroxyl chains); a group added in place of an H (ring methyl, ethyl ester)
is a neutral CL&P/OPLS-AA group and the carbon it sits on takes the charge of the H it replaces. fftool finds every
bond (counts checked against RDKit) and reports no missing angle, torsion or improper for any of them.

| Ions | Liquids | Charges | Terms added (`clp_ext.ff`) |
|---|---|---|---|
| [HOC2MIM], [HOEPY] | 6 | CL&P c2OHc1im chain (C2O, OH, HO) on the imidazolium or pyridinium ring | NA-CT-CT-OH torsion, analog NA-CT-CT-OY (CL&P alkoxy imidazolium); missing in CL&P's own c2OHc1im too |
| [HOC3MIM] | 1 | OPLS-AA CH2OH (CTO, HCO, OH, HO; neutral) after C1A, C2 | CT-CT-CT-OH torsion from CL&P's des.ff |
| [HMPY], [PMPY], [C4MPY] | 4 | CL&P pyridinium; 3-methyl CT/HC, ring carbon CAPX = CAPM + HAP (0.08) | CT-CA-CA-NA, analog NA-CA-CA-CA (AMBER aromatic) |
| [COCMPYR] | 1 | CL&P pyrrolidinium; N-CH2-O carbon C1AO = C1A + COM + 2 HC (0.16) | NT-CT-OY angle and two torsions, analogs CT-CT-OY, CT-NT-CT-CT, CT-OY-CT-CT |
| [PMPip] | 1 | CL&P pyrrolidinium types; extra ring CH2 is CS/HC (neutral) | none |
| [thma] | 1 | CL&P des.ff cholinium chain (COL, OH, HO) three times | none (des.ff) |
| [MDEGSO4] | 2 | CL&P ethyl sulfate head; ether chain OPLS-AA (CSO, OY, C3O, HY; neutral) | OC-CT-CT-OY, analog OY-CT-CT-OY |
| [NfO] | 2 | CL&P triflate SO3 (SBT, OTF); chain as BETI and fluoroalkyl (C1F/F1, CSF, CEF/F) | CF-CF-CF-FB, analog CF-CF-CF-F |
| [C3F7CO2] | 1 | CL&P trifluoroacetate; alpha CF2 CFA2 (0.20) keeps the CF3 group's -0.20 e | CF-CF-CO angle and three torsions, analogs CT-CT-CO, CF-CF-CF-CT, CT-CT-CO-O2, CT-CF-CF-F |
| [aMIM] | 1 | CL&P imidazolium; allyl OPLS-AA opls_142-144, =CH- +0.13 (0.015) | OPLS-AA alkene types and terms; NA-CT-CM angle and NA/CW/CR torsions from their CT analogs |
| [DMPO4], [DEPO4] | 4 | OPLS-AA dimethyl phosphate (opls_440-444); ethyl CH2 0.30 - 0.03 | OPLS-AA phosphate terms; CT-CT-OP-PD analog CT-CT-OY-CT (oplsaa.ff's value is marked as a guess) |

These 24 liquids are checked against measured densities and CO2 Henry constants like the others
(`features_vs_reference.csv`); the model step can test them separately (their ions are the `EXTENDED` list).

## Protocol (per liquid, one Mahameru node, 64 ranks)

1. Packmol box of about 15,000 atoms (227-682 ion pairs) at 80 % of the estimated density; 10 CO2 inserted at random.
   The density estimate is the ions' van der Waals volume (RDKit) with a packing factor fitted to the measured
   densities of [BMIM][BF4], [PF6] and [Tf2N] (0.645; within 2 % for those three); the NPT stages relax it.
2. Energy minimisation; 0.2 ns NVT at 500 K; 1 ns NPT at 500 K; 1 ns cooling to 298.15 K; 1 ns NPT at 298.15 K.
3. 5 ns NPT production at 298.15 K, 1 bar, frames every 20 ps.
4. Widom insertion of an 11th CO2 into each of the 251 frames, 10^6 insertions per frame.
5. Analysis on the node: density and volume, centre-of-mass RDFs with coordination numbers (cation-anion,
   cation-cation, anion-anion, CO2-anion, CO2-cation), Bondi free volume (`gmx freevolume`, probe radius 0).

2 fs time step with h-bond constraints by default (`DT=0.001 sbatch submit.sh` for 1 fs): the step 4.4 check
(16 Dec, `../md_forcefield/checks44.sh`) found density, free volume and coordination numbers within 0.4 % of the 1 fs
run at twice the speed. About 1.6 h per liquid, about 7 days for all 105.

## Running

On Mahameru, in this folder (with `../md_forcefield/build.py` and `../md_henry/` next to it):

    bash test_inputs.sh          # login node, about 45 min; then check test/summary.txt and delete test/
    sbatch submit.sh             # every liquid; the job queues one follow-on job while liquids are left
    touch STOP                   # end the chain after the running job

The login node sometimes kills a Packmol run; `bash test_inputs.sh <name>` after deleting `test/<name>` repeats
one liquid. Checked 16 Dec: all 81 pass (every stage and the Widom insertion through grompp with only the Berendsen
warning of the three Berendsen stages, 10 CO2 inserted, charges +-0.8 e, selections right); 17 Dec: the 24 liquids
with ions built from fragments pass the same check (fftool's only warnings come from CL&P's own [MeSO4] and [PF6]
files, as for the first 81).

Each finished liquid has `<name>/results/` (small text files) and `results/done`. Copy the `results/` folders to the
same place here and run `python scripts/extract_md_features.py` from the repository root.

## Features (`features.csv`)

`rho` (g/cm3), `vm_nm3` (volume per ion pair), `ffv` (Bondi free volume), `cn_ca`, `cn_cc`, `cn_aa`, `cn_co2_a`,
`cn_co2_c` (coordination numbers at the first RDF minimum, with the minimum's position), `mu_ex` (CO2 excess chemical
potential, kJ/mol, with bootstrap SE `mu_se` and `top_frame_share`, the weight of the most favourable frame),
`u_tot`, `u_vdw`, `u_coul` (Boltzmann-weighted insertion energies), `H_bar` (CO2 Henry constant at 298.15 K).
