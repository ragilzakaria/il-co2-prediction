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

Files:
- `systems.tsv`: the systems; `forcefields.txt`: the force-field checkouts (commits) on Mahameru
- `build.py`: boxes and topologies (fftool + Packmol for CL&P, charges scaled by 0.8; Acevedo's ITP files for OPLS)
- `mdp/`: run settings; `submit.sh`: the whole chain, resumable (submit again after a timeout); `bench.sh`: speed test
- `<system>/results/`: energy-file extracts copied back from Mahameru; `results.tsv`: from `scripts/analyze_md_forcefield.py`
