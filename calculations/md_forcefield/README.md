# Step 4.1: force fields for the bulk liquid

Density and viscosity at 298.15 K of [BMIM][BF4], [BMIM][PF6] and [BMIM][Tf2N], checked against experiment and the
simulations of Doherty et al. 2017 (`data/literature_reference/raw/doherty2017_md.csv`), before MD features are
computed for the dataset liquids (steps 4.3-4.4).

| System | Force field | Purpose |
|---|---|---|
| `bmim_bf4_opls` | 0.8*OPLS-2009IL (Doherty et al. 2017) | checks our protocol: must reproduce their 1.150 g/cm3 and 97.8 cP |
| `bmim_bf4_clp`, `bmim_pf6_clp`, `bmim_tf2n_clp` | CL&P, charges scaled to +-0.8 e | the force field for the dataset liquids (covers imidazolium, pyridinium, pyrrolidinium, ammonium, phosphonium and most anions) |

Protocol (Doherty et al. 2017, *J. Chem. Theory Comput.* 13, 6131, Molecular Dynamics and Viscosity sections):
500 ion pairs from Packmol, steepest descent 5000 steps, 1 fs, h-bond constraints (LINCS), PME electrostatics and
LJ-PME, 1.3 nm cut-offs, v-rescale at 298.15 K, 5 ns NPT equilibration with Berendsen at 1 bar; viscosity by the
periodic-perturbation method, 10 ns per acceleration amplitude (they used 4-8 amplitudes in 0.01-0.24 nm/ps^2),
extrapolated linearly to zero amplitude (we average the Newtonian plateau instead, see below). Differences from theirs: a hot start (0.2 ns NVT and 2 ns NPT at 500 K,
1 ns cooling) because our boxes start from Packmol at 80 % density; a 20 ns production with C-rescale instead of
40 ns with Berendsen; three low amplitudes (0.01, 0.02, 0.03 nm/ps^2), 30 ns each, in NVT from the production frame
nearest the mean volume; GROMACS 2023.3 instead of 5.0.7.

Why low amplitudes and 30 ns: a first pass with 10 ns at 0.02, 0.05, 0.10 and 0.15 nm/ps^2 on `bmim_bf4_opls`
(9 Dec, kept in `<system>/results/visc_10ns/`) gave 93 +- 15, 35 +- 3, 5.5 and 2.1 cP at 298-302 K: strong shear
thinning above 0.02 (peak shear rates about 2e8 s^-1 at 0.02 and 1e9 s^-1 at 0.05), so a straight line through those
amplitudes is meaningless (12.5 cP at zero). Only the near-Newtonian range can be used, and there the noise
grows as 1/amplitude, hence three times longer runs. Density of the same system: 1.149 g/cm3 (Doherty 1.150).

The 30 ns runs (10 Dec) put the onset of thinning between 0.02 and 0.03: 100 +- 10, 105 +- 10 and 73 +- 2 cP at
0.01, 0.02 and 0.03. A straight line through the three is still pulled down by the last point (122 +- 19 cP at zero,
with a meaningless slope), so the analysis now takes the weighted mean over the Newtonian plateau instead: amplitudes
from the smallest up while each agrees with the mean of the ones before within twice the combined standard error.
OPLS [BMIM][BF4]: **102 +- 7 cP** from 0.01 and 0.02 (0.03 flagged as thinning), Doherty 97.8 (+4 %), experiment
109.8 (-7 %): the protocol reproduces Doherty's viscosity as well as their density. The 0.03 runs of the other
liquids stay as the check that their plateau reaches 0.02.

CL&P (charges x0.8), first liquid (12 Dec): [BMIM][BF4] 1.138 g/cm3 (exp 1.209, -5.9 %) and **46 +- 2 cP** from
0.01 and 0.02 (53 and 45 cP; 0.03 gives 34 cP and is flagged as thinning), exp 109.8 (-58 %). Checked: the topology
has the CL&P charges times 0.8 (B +0.768, F -0.392, ring N +0.120), geometric mixing, fudge 0.5/0.5, as in il.ff.
Published comparison (Goloviznina et al. 2019, CL&Pol paper, Table 3; Green-Kubo, in
`data/literature_reference/`): CL&P with full charges gives viscosities 5-20 times too high (e.g. [BMIM][BF4] 347
against 18.7 cP at 343 K); with charges x0.8 the imidazolium liquids come out at 0.55-2.6 times experiment
([EMIM][BF4] 20 +- 2 against 17.4 cP at 323 K, [EMIM][DCA] 7.6 against 13.9, [BMIM][Tf2N] 54 +- 28 against
20.6) and densities 2.4-7.0 % low. So our density is typical of scaled CL&P, and our viscosity (0.42 times
experiment at 298 K) is at the low end of that spread, lower than their closest analogue [EMIM][BF4]; no published
x0.8 CL&P value for [BMIM][BF4] at 298 K was found. Reading: scaled CL&P gets the liquid's structure roughly right
but not its dynamics, which is what the CL&Pol authors report too.

Second liquid (14 Dec): [BMIM][PF6] 1.305 g/cm3 (exp 1.363, -4.3 %; Doherty OPLS x0.8 1.315) and **138 +- 5 cP**
from 0.01 and 0.02 (169 +- 22 and 136 +- 5 cP; 0.03 gives 89 cP and is flagged as thinning), exp 282.0 (-51 %;
Doherty OPLS x0.8 264.4). The 0.01 and 0.02 values pass the plateau test only because 0.01 is noisy; a liquid this
viscous may already thin at 0.02, so 169 +- 22 cP (0.01 alone, -40 %) is the upper estimate. Either way scaled CL&P
gives about half the experimental viscosity for both [BMIM] liquids, with densities 4-6 % low, while OPLS x0.8 with
the same protocol is within 7 % for [BMIM][BF4].

Third liquid (16 Dec): [BMIM][Tf2N] 1.411 g/cm3 (exp 1.436, -1.7 %; Goloviznina's x0.8 CL&P 1.385 against 1.414 at
323 K, -2.1 %) and **85 +- 5 cP** from 0.01 alone, exp 51.2 (+67 %); 0.02 gives 59 and 0.03 gives 42 cP. Here the
0.01 run is the steadier one (3 ns blocks 69-117 cP, all but one above 59), so the plateau test flags 0.02 as
thinning. Too high a viscosity for [BMIM][Tf2N] matches Goloviznina's x0.8 CL&P value (54 +- 28 against 20.6 cP at
323 K, 2.6 times). In all three CL&P liquids the viscosity drops from 0.01 to 0.02 (53 to 45, 169 to 136, 85 to
59 cP), so 0.01 is the closer estimate of the Newtonian value throughout: 53 (-52 %), 169 (-40 %) and 85 cP (+67 %).
**Step 4.1 summary:** scaled CL&P gives densities 2-6 % low and viscosities within about a factor of 2 either way,
in line with the published x0.8 CL&P results. Step 4.4 therefore keeps to structural and thermodynamic features
(density, free volume, coordination, CO2 solvation) and leaves out dynamics.

## Step 4.4 short protocol (15 Dec)

How long must each of the 110 liquids be simulated for the step 4.4 features? Measured on the finished step 4.1
production runs ([BMIM][BF4] CL&P and OPLS, [BMIM][PF6], [BMIM][Tf2N]; 500 ion pairs, 20 ns, frames every 20 ps)
in 1 ns blocks: `convergence.sh` (light `gmx energy`, `gmx rdf`, `gmx freevolume` on the Mahameru login node),
`scripts/check_md_convergence.py` (tables `convergence_windows.csv`, `convergence_equilibration.csv`,
`convergence_tpi.csv`; the block files in `<system>/conv/` stay out of git). "Noise" is the spread of a feature over
the non-overlapping w-ns windows of one run; "signal" is its spread across the three CL&P liquids, which share a
cation, so the spread across the 110 dataset liquids will be larger and the ratios below are conservative.

| Feature | noise / signal, 1 ns | 5 ns | 10 ns | 20 ns values (BF4 / PF6 / Tf2N, CL&P) |
|---|---|---|---|---|
| Density | 0.006 | 0.003 | 0.004 | 1.138 / 1.305 / 1.411 g/cm³ |
| Cation-anion first-shell coordination number | 0.030 | 0.012 | 0.011 | 5.85 / 7.01 / 6.38 |
| Cation-cation coordination number | 0.037 | 0.016 | 0.013 | 12.9 / 12.7 / 14.3 |
| Anion-anion coordination number | 0.016 | 0.010 | 0.009 | 15.6 / 16.2 / 11.3 |
| Fractional free volume (Bondi, probe radius 0) | 0.26 | 0.16 | 0.13 | 0.221 / 0.214 / 0.215 |
| RDF peak heights and positions | 0.2-0.95 | 0.1-0.9 | 0.06-0.9 | nearly the same in all three |

- **Coordination numbers and density are converged after 1-2 ns.** The free volume needs about 5 ns here, but only
  because the three test liquids differ so little (0.214-0.221); across the dataset its spread is larger.
- **RDF peak heights and positions are not usable features:** the cation-cation peak hardly differs between the
  liquids (noise/signal 0.5-0.9 even at 10 ns) and peak positions sit on the 0.005 nm grid.
- **Equilibration is fast.** After the 500 K anneal and cooling, the density in 0.5 ns chunks of the 5 ns NPT run is
  within 0.3 % of the production mean from the first chunk for all four liquids (slowest: [BMIM][PF6], 1.300 →
  1.304 g/cm³ over 5 ns, 2 % of the density signal).
- **Widom insertion of CO₂** (`tpi.mdp`, `tpi_test.sh`): GROMACS test-particle insertion works on our files with a
  plain LJ cut-off and analytic tail (it supports neither LJ-PME nor OpenMP), about 45 µs per insertion on one core.
  A first test on [BMIM][BF4] CL&P (21 frames × 100,000 insertions) gives μ_ex = -4.6 ± 1.8 kJ/mol, H = 20 bar
  (9-41; experiment 59.0 ± 2.6 bar, Anthony et al. 2005), but it is **not converged**: one frame carries half the
  weight and the running mean was still rising. It needs about 100× more sampling (200 frames × 10⁶ insertions,
  about 3 h on one core, a few minutes on a 64-core node). The Mahameru login node stops such runs (the
  [BMIM][Tf2N] test was killed after 16 s, as was a CO₂-sized free-volume probe), so this goes into a compute job.

**Proposed protocol per liquid** (charges × 0.8; step 4.2 found no measurable effect of the scaling on K_H for [BMIM][Tf2N]):
1. Box of about 15,000 atoms (227-682 ion pairs across the 110 liquids, at least 150), plus 10 CO₂ (x ≈ 0.02, for
   CO₂-anion and CO₂-cation coordination numbers); Packmol, fftool, CL&P.
2. Minimisation; NVT 500 K 0.2 ns; NPT 500 K 1 ns; cooling 1 ns; NPT 298 K 1 ns.
3. Production NPT 5 ns, frames every 20 ps.
4. Features: density, free volume, the three ion coordination numbers, CO₂-anion and CO₂-cation coordination
   numbers, and from Widom insertion on 200 frames the CO₂ excess chemical potential, Henry constant and its van der
   Waals and electrostatic parts.

**Cost:** 8.2 ns per liquid. At 1 fs a 15,000-atom box runs at about 65-70 ns/day on one 64-core node (step 4.1),
so about 3 h per liquid, **about 13 days of node time for all 110** (one job at a time, 7-8 liquids per 23 h job),
plus a few minutes of Widom insertion each. A 2 fs time step with the same h-bond constraints would roughly halve
this (about 7 days), if it reproduces the 1 fs density, free volume and coordination numbers.

**Still to test before step 4.4 starts:** `checks44.sh`, called once at the start of the step 4.2 job (`../md_henry/submit.sh`, about 1.5 h; writes `checks44.done`), results read by `scripts/check_md_convergence.py` (`convergence_tpi.csv`, `convergence_2fs.csv`):
- Widom convergence: 200 frames × 10⁶ insertions on the four step 4.1 runs; compare with the step 4.2 free-energy
  result for the same force field, which tells whether the cheap insertion method can stand in for it.
- 2 fs against 1 fs: 5 ns of [BMIM][BF4] CL&P at 2 fs, compared with the 1 fs run.

**Check results (16 Dec, first 1 h 14 min of step 4.2 job 583213):**
- **Widom insertion converges** with 201 frames × 10⁶ insertions (3 min per liquid on 64 cores): no frame carries more
  than 9 % of the weight (half, in the 21-frame test), and the bootstrap error of μ_ex is 0.24-0.33 kJ/mol, i.e.
  ±10-14 % on the Henry constant. CL&P x0.8 at 298 K (`convergence_tpi.csv`): [BMIM][BF4] **74 bar** (68-82),
  [BMIM][PF6] **60 bar** (52-68), [BMIM][Tf2N] **43 bar** (39-47), against experiment 59.0, 53.4 and 33.0 bar at
  25 °C (Anthony et al.): 12-29 % too high, in the right order. Kerlé et al. 2017 (full-charge CL&P refinement, free
  energy, 300 K) report 28 ± 3 bar for [BMIM][Tf2N]. The 20 bar of the 21-frame test was an unconverged value.
  Whether Widom agrees with the free-energy method for the same force field is what step 4.2 answers.
  **Step 4.2 answer (19 Dec, `../md_henry/README.md`):** Widom μ_ex is 0.43–0.45 kJ/mol above the free-energy
  (MBAR) value in [BMIM][BF4] and [BMIM][Tf2N], so K_H about 19 % higher, the same in both; the ratio between the
  liquids agrees (1.75 against 1.77; experiment 1.79). Widom is fit for relative values (step 4.4 features). The OPLS run
  was skipped (`make_top.py` needs the `[ atomtypes ]` in the .top, which the OPLS topology includes from a file;
  OPLS is not used in step 4.4).
- **2 fs reproduces 1 fs** (`convergence_2fs.csv`; 5 ns at 2 fs against 20 ns at 1 fs, [BMIM][BF4] CL&P): the density
  (+0.12 %) and the cation-cation coordination number (+0.28 %) differ by 5-7 standard errors but by only 1 % and
  4 % of their spread between liquids; free volume (-0.4 %), the other coordination numbers (≤ 0.1 %) and the RDF
  peaks agree within the 5 ns noise. 138 ns/day against about 68 at 1 fs, no LINCS warnings. **Step 4.4 runs at
  2 fs** (now the default in `../md_features/submit.sh`): about 5.5 days of node time for the 81 liquids instead of 10.

**Pipeline (16 Dec):** `../md_features/` runs this protocol for the 81 liquids CL&P covers (its README). One change
from the numbers above: the coordination numbers are taken at the first minimum of each run's own RDF, smoothed over
0.08 nm (`scripts/extract_md_features.py`), since there is no 20 ns reference run for the dataset liquids.

## Force-field coverage of the dataset (15 Dec, for steps 4.3-4.4)

`scripts/check_clp_coverage.py` (table `clp_coverage.csv`) types each of our 62 ions with CL&P base types from its
SMILES and looks up every bond, angle and proper torsion in il.ff (commit in `forcefields.txt`). Checked: the typing
matches CL&P's own files atom for atom for the 26 ions that have one, and fftool reports the same missing torsion
for CL&P's own [HOC2MIM] file (OH-CT-CT-NA) that the script finds.

| Group | ILs | Rows | What is needed |
|---|---|---|---|
| ready now (all terms in il.ff, published charges) | 81 of 110 | 10,953 (91.1 %) | nothing |
| fill missing terms / rebalance charges | 19 | 631 (5.2 %) | a few torsions or angles from OPLS-AA analogues, fragment charges summed to an integer |
| new parameters | 10 | 442 (3.7 %) | atom types CL&P does not have |

- Missing terms: OH-CT-CT-NA ([HOC2MIM], [HOEPY]; in CL&P's own [HOC2MIM] file too), CT-CT-CT-OH ([HOC3MIM]),
  CT-CA-CA-NA (3-methylpyridinium: [HMPY], [PMPY], [C4MPY]), OC-CT-CT-OY ([MDEGSO4]), CF-CF-CF-FB ([NfO]),
  CF-CF-CO and three torsions ([C3F7CO2]), NT-CT-OY and two torsions ([COCMPYR], an N-CH2-O ether). Charges built
  from fragments for [MDEGSO4], [NfO], [C3F7CO2], [HOC3MIM], the 3-methylpyridiniums, [HOEPY], [COCMPYR], [PMPip]
  (piperidinium) and [thma]; [N1,1,1,2-OH] (cholinium) has charges in CL&P's des.ff.
- New parameters: dialkyl phosphates [DMPO4], [DEPO4] (4 ILs), tetracyanoborate [TCB] (2), [methide], [HSO4],
  triethylsulfonium [S222], allyl ([aMIM], an alkene carbon).
- Of the 7 anions the model predicts worst (leave-one-anion-out MAE above 0.06, `paper/data/baselines_by_anion.csv`),
  4 are ready now ([MeSO3] 0.079, [SCN] 0.079, [NO3] 0.068, [TFA] 0.060), 2 need only a few added terms ([NfO] 0.115,
  [MDEGSO4] 0.098) and 1 needs new parameters ([TCB] 0.073). [methide] (0.031) and [HSO4] (0.044) are predicted well.

Published parameters for the 10 uncovered ILs (searched 15 Dec):
- Dialkyl phosphates ([DMPO4], [DEPO4]; 4 ILs, 181 rows): OPLS-AA has all-atom dimethyl phosphate (opls_440-444, in
  GROMACS's `oplsaa.ff`, CHELPG 6-31+G* charges). CL&P is built on OPLS-AA (same functional form, geometric mixing,
  1-4 scaling 0.5), so these can be used directly; diethyl phosphate adds OPLS-AA ethyl groups.
- Allyl ([aMIM]; 1 IL, 33 rows): OPLS-AA alkene types (opls_141-144) on CL&P's imidazolium.
- Tetracyanoborate ([TCB]; 2 ILs, 130 rows): only united-atom or refitted models were found (Koller et al., Mol. Phys.
  110 (2012), three UA force fields for [EMIM][TCB], density within 0.5 %; Koller et al., J. Phys. Chem. B 121 (2017)
  4145, a model optimised to experiment and transferred to longer cations); neither is a CL&P-compatible all-atom set.
  Build it the CL&P way: CL&P's nitrile types (as in [DCA] and [C(CN)3]), B-C bond and C-B-C angle from a DFT scan,
  CHELPG charges. Babarao et al., J. Phys. Chem. B 115 (2011) (doi 10.1021/jp205399r) simulated CO2 in [EMIM][TCB];
  its force field could not be read (no open full text).
- [methide] (1 IL, 21 rows), [S222] (1 IL, 74 rows): no published all-atom set found (OPLS-AA has neutral sulfides,
  not sulfonium); would need new charges and a few new terms, built from CL&P's [Tf2N] and OPLS-AA sulfide fragments.
- [HSO4] (1 IL, 3 rows): no set found; not worth building for 3 points.

17 Dec: the 19 ILs of the second group and the 5 dialkyl phosphate and allyl ILs are now built for step 4.4, from
published CL&P and OPLS-AA fragments with the missing terms added (`../md_features/clp_ext.ff`; ions, charges and
the source of every term in `../md_features/README.md`, "Ions built from fragments"). Step 4.4 then covers 105 of
the 110 ILs and 11,798 of the 12,026 rows (98.1 %). Left: [TCB] (2 ILs), [S222], [methide], [HSO4] (228 rows).

Files:
- `systems.tsv`: the systems; `forcefields.txt`: the force-field checkouts (commits) on Mahameru
- `build.py`: boxes and topologies (fftool + Packmol for CL&P, charges scaled by 0.8; Acevedo's ITP files for OPLS)
- `mdp/`: run settings; `submit.sh`: the whole chain, resumable (submit again after a timeout); `bench.sh`: speed test
- `<system>/results/`: energy-file extracts copied back from Mahameru; `results.tsv`: from `scripts/analyze_md_forcefield.py`
