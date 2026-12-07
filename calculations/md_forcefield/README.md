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
extrapolated linearly to zero amplitude. Differences from theirs: a hot start (0.2 ns NVT and 2 ns NPT at 500 K,
1 ns cooling) because our boxes start from Packmol at 80 % density; a 20 ns production with C-rescale instead of
40 ns with Berendsen; four amplitudes (0.02, 0.05, 0.10, 0.15 nm/ps^2) in NVT from the production frame nearest the
mean volume; GROMACS 2023.3 instead of 5.0.7.

Files:
- `systems.tsv`: the systems; `forcefields.txt`: the force-field checkouts (commits) on Mahameru
- `build.py`: boxes and topologies (fftool + Packmol for CL&P, charges scaled by 0.8; Acevedo's ITP files for OPLS)
- `mdp/`: run settings; `submit.sh`: the whole chain, resumable (submit again after a timeout); `bench.sh`: speed test
- `<system>/results/`: energy-file extracts copied back from Mahameru; `results.tsv`: from `scripts/analyze_md_forcefield.py`
