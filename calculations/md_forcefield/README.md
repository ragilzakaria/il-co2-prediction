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

Files:
- `systems.tsv`: the systems; `forcefields.txt`: the force-field checkouts (commits) on Mahameru
- `build.py`: boxes and topologies (fftool + Packmol for CL&P, charges scaled by 0.8; Acevedo's ITP files for OPLS)
- `mdp/`: run settings; `submit.sh`: the whole chain, resumable (submit again after a timeout); `bench.sh`: speed test
- `<system>/results/`: energy-file extracts copied back from Mahameru; `results.tsv`: from `scripts/analyze_md_forcefield.py`
