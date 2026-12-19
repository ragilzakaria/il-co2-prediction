# Paper v2: outline (draft 19 Dec 2026)

This is the plan for the second paper, roadmap step 6.1. The first manuscript (`main.tex`, `sections/`) is the
honest-validation version of the thesis model; it stays as it is, and parts of it (data curation, QM workflow) become
appendices here. All numbers below are the current ones, with their source files; they are recomputed from the
benchmark files (`benchmark/`) in the final evaluation pass (gap M3).

Format assumed: a machine-learning paper with about 9 pages of main text and an unlimited appendix, double-blind
(anonymised code and data link at submission).

## Working title

**Identity or information? Testing whether physical descriptors let models generalise to unseen components, with CO₂
solubility in ionic liquids**

Shorter alternative: *Do physical descriptors transfer to unseen ions? A grouped-shift benchmark and null test for CO₂
solubility in ionic liquids.*

## The argument in six steps

1. Many property-prediction datasets are built from **components** (here a cation and an anion), and the real use is
   predicting combinations with a component never seen in training. Random splits hide this: the same models that
   reach MAE 0.014 in x(CO₂) on a random split reach 0.037–0.051 on unseen anions, about three times worse.
2. The usual fix is to add physics: descriptors from quantum chemistry, COSMO-RS or molecular dynamics. But with few
   components (23 anions), **any** per-component vector can act as an identifier. A model can then look better in
   training and still not transfer.
3. We propose an **ion-level null test**: permute the descriptor vectors among the components of the same kind and
   refit. A descriptor carries transferable information only if it beats its own shuffled copies on held-out
   components. Ten random numbers per ion make unseen-anion predictions worse (0.059 against 0.051 for atom
   counts), and a plausible physical feature (the ion-pair binding energy) does **worse than its shuffled copies**:
   it works as an anion label.
4. We release a **benchmark** to measure this: 12,026 verified data points, 110 ionic liquids (39 cations, 23
   anions, 167 publications), fixed group splits, and nine feature levels from atom counts to COSMO-RS (and MD),
   with the null test built in.
5. On it, we compare physics features with **learned and pretrained representations** (Chemprop, CheMeleon, MACE
   embeddings, TabPFN). Pretrained embeddings without any physics come close per anion, and errors are
   complementary. TabPFN on our physics features has the best mean per-anion MAE (0.0422), but it generalises worst
   to the two large fluoroanions ([BF4], [PF6]), and its implied Henry constants show it (point 6).
6. Under group shift, **uncertainty and physics constraints** need group-aware treatment:
   - Ensemble disagreement covers only 56 % of a new anion's points at a nominal 90 %.
   - Anion-grouped conformal calibration keeps 93–95 %.
   - Projecting predictions onto Henry's law per liquid removes every pressure violation and improves every
     tree model (boosting 0.0368 → 0.0361, 17 of 23 anions). TabPFN, already smooth in T and P, is unchanged.
   - The projection also reads off Henry constants, a check against independent experiment that the MAE does not
     give. For unseen anions they rank like experiment for boosting (Spearman 0.75) and for the boosting + MACE
     average (0.87, the best model on every measure). For TabPFN the rank is 0.15: its [BF4] and [PF6] liquids come
     out at 30–80 % of the experimental K_H.

## Contributions (as the introduction will list them)

1. **ILCO2Bench**, a grouped-shift benchmark for mixtures of components:
   - data with per-point provenance;
   - fixed leave-anion/cation/IL-out splits;
   - nine ready feature levels with their compute cost;
   - reference results and an evaluator.
2. **The ion-level (component-level) null test**, a simple protocol, general to any component-based dataset, that
   separates descriptors that carry information from descriptors that only identify a component. It comes with a
   nested-selection check and the advice to report the group-averaged metric next to the pooled one.
3. **An empirical study on the benchmark**:
   - which levels of physics transfer to unseen anions;
   - how they compare with learned and pretrained representations;
   - how standard uncertainty estimates fail under group shift, and that group-calibrated conformal intervals hold.
4. **Physics in the model:** a per-liquid Henry-law projection that is exactly consistent with thermodynamics at low
   pressure, improves accuracy and gives Henry constants for unseen anions. The MD and QM features are validated
   against published experiments and high-level calculations.

## Section plan (main text about 9 pages)

| § | Section | Pages | Content | Sources |
|---|---|---|---|---|
| 1 | Introduction | 1.0 | Component-based datasets and the deployment question; random-split optimism (thesis R² 0.986 → 0.83 on unseen anions); identifier risk; contributions | ROADMAP Phase 0, 1 |
| 2 | Related work | 0.5 | ML for CO₂ solubility in ILs (mostly random splits); OOD and group-shift benchmarks for molecules (scaffold splits, WILDS-style group splits); y-randomisation and permutation importance in QSAR (label shuffling, not component-level feature shuffling); group-conditional and cross-conformal prediction; shape-constrained and physics-informed models | literature search (gap M5) |
| 3 | Problem and benchmark | 1.25 | Setup: (cation, anion, T, P) → x(CO₂); groups; splits; metrics (pooled and anion-averaged MAE, and why both: [Tf2N] is 34 % of rows); curation (ILThermo, consistency checks, exclusions); feature levels with cost per ion | `benchmark/README.md`, `data/README.md` |
| 4 | The component-level null test | 1.0 | Definition (permute per-ion vectors within kind, per-IL values among ILs; refit; compare with the held-out error); what it detects; seeds and draws; nested selection; worked example of an identifier feature | `benchmark/ilco2bench.py null`, `scripts/check_*_feature.py` |
| 5.1 | Cost of group shift | 0.4 | Same model and features on five splits | `benchmark/results/reference_gb_summary.csv` |
| 5.2 | Feature ladder | 1.0 | Nine levels plus MD; null bands per level and per anion; ion-pair energies as the negative rung | `reference_gb_summary.csv`, `paper/data/*_feature_null.csv`, `*_summary.csv`, `descriptor_noise_*.csv` |
| 5.3 | Learned and pretrained representations | 0.8 | Chemprop, CheMeleon, MACE-OFF23 and MACE-OMOL embeddings, TabPFN on three feature sets; per-anion comparison; averaging | `paper/data/baselines_*.csv` |
| 5.4 | Uncertainty under group shift | 0.8 | Row-wise vs anion-grouped conformal, GP, ensemble; coverage per anion; does width flag bad anions | `conformal_*.csv`, `conformal_law_*.csv`, `gp_uncertainty_*.csv` |
| 5.5 | Physics in the model | 0.5 | Monotonic constraints (cost); Henry-law projection (gain for trees, none for TabPFN, zero violations); Henry constants for unseen anions against experiment as a diagnostic (boosting, average, TabPFN) | `physics_law_*.csv`, `projection_baselines_*.csv`, `monotonic_*.csv` |
| 6 | Discussion and limitations | 0.6 | 23 anions; one target; [Tf2N] dominance; data from many labs; classical force fields (×0.8 charges); what transfers and why | |
| 7 | Conclusion | 0.2 | | |

## Figures (main text)

| Fig | What it shows | Data | Status |
|---|---|---|---|
| 1 | (a) Cation × anion matrix of the data (points per IL, sparse); (b) MAE of one model on the five splits; (c) the pipeline from ion to liquid, with the feature levels and their cost | `benchmark/points.csv`, `reference_gb_summary.csv` | data ready |
| 2 | Feature ladder: pooled and anion-averaged MAE per level against compute cost, each with its shuffled-feature null band | `reference_gb_summary.csv`, null tables | needs the null runs per level on the benchmark files (M3) and the MD rung (M1) |
| 3 | Null test per anion: effect of a feature set against its null band (better / inside / worse), for DFT, σ-moments, K_H, ion-pair energy | `descriptor_noise_summary.csv`, `sigma_moments_feature_summary.csv`, `cosmors_feature_summary.csv`, `ionpair_feature_null.csv` | data ready |
| 4 | Per-anion MAE of physics features vs pretrained and learned representations (paired dots, sorted by anion size of data) | `baselines_by_anion.csv` | Chemprop and CheMeleon missing (M2) |
| 5 | Coverage per held-out anion at 90 % for ensemble spread, ensemble + OOB, GP, row-wise and anion-grouped conformal | `gp_uncertainty_by_anion.csv`, `conformal_by_anion.csv`, `conformal_law_by_anion.csv` | data ready |
| 6 | (a) A held-out-anion isotherm set: boosting vs Henry projection vs data; (b) predicted vs experimental Henry constants for unseen anions, for boosting, the average and TabPFN | `physics_law_palomar.csv`, `projection_baselines_palomar.csv`, `conformal_predictions.csv` | data ready |

## Tables (main text)

| Table | Content | Data |
|---|---|---|
| 1 | Benchmark at a glance: points, ILs, cations, anions, sources, splits, feature levels and their cost | `benchmark/README.md` |
| 2 | Main results: every method × split, pooled and anion-averaged MAE ± seed SD, anions better than reference, Wilcoxon p | `reference_gb_summary.csv`, `baselines_summary.csv` |
| 3 | Uncertainty at 90 %: mean coverage per anion, anions below 80 %, width, interval score, width-error correlation | `conformal_overall.csv`, `conformal_law_overall.csv`, `gp_uncertainty_overall.csv` |

## Appendix plan

- **A. Data**: sources, curation rules and exclusions (711 points), consistency checks, pressure kinds, imbalance;
  datasheet (from `benchmark/README.md` and `data/README.md`).
- **B. Quantum chemistry**:
  - protocol (`docs/QM_PROTOCOL.md`): conformer search, r²SCAN-3c, ωB97X-D3/def2-TZVPD;
  - validation: 3.7 kJ/mol MAD against CCSD(T) over 66 ion pairs; anion HOMO rank 0.96 against published ionisation
    energies (`calculations/benchmark_ion_pairs/RESULTS.md`);
  - conformer choice and the training-range check ([MDEGSO4] LUMO).
- **C. COSMO-RS**: σ-moments and Henry constants. Against Palomar 2011: spread 0.19 in ln, Spearman 0.89 (COSMOtherm
  0.212); the conformer choice hardly matters (`calculations/cosmors/conformer_check_*.csv`).
- **D. Molecular dynamics** (`calculations/md_forcefield/`, `calculations/md_henry/`, `calculations/md_features/`):
  - CL&P ×0.8 densities and viscosities against experiment and Doherty 2017;
  - free-energy Henry constants within 6–7 % of experiment for [BMIM][Tf2N] and [BMIM][BF4] (PF6 pending);
  - Widom insertion against the free energy (constant offset, ratio kept);
  - short-protocol convergence; feature definitions.
- **E. Models and compute**: hyperparameters, seeds, nested selection, compute per level (CPU hours, GPU hours).
- **F. Per-anion tables** for every main-text comparison.
- **G. Null-test details**: draws, within-kind permutation, per-IL features, the column-order effect (about 0.0005).
- **H. Conformal methods**: definitions of the eight variants and the Henry-centred intervals.
- **I. GP and ensembles**: kernels, subsampling (15 and 30 rows per IL).
- **J. Further baselines**: MACE-OFF23 variants, combined models, the 50/50 average.
- **K. ΔH_sol check** of the Henry-law temperature term against 13 published enthalpies (`dHsol_check.csv`).

## Draft abstract (numbers to update)

> Property-prediction datasets built from components (cations and anions, solvents and solutes) are used to
> predict combinations that contain a component never seen in training. We show for CO₂ solubility in ionic
> liquids that this setting triples the error of models that look excellent on random splits. We also show that
> adding per-component descriptors can make it worse, because with few components any descriptor vector can act
> as an identifier. We propose a component-level null test, which permutes descriptor vectors among components and
> asks whether a feature beats its own shuffled copies on held-out components. We release ILCO2Bench: 12,026
> verified measurements for 110 ionic liquids, fixed group splits, and nine feature levels from atom counts to
> quantum chemistry, COSMO-RS and molecular dynamics. On it:
> - liquid-level physics (σ-moments, COSMO-RS Henry constants) transfers to unseen anions, while gas-phase
>   ion-pair binding energies do worse than their shuffled copies;
> - pretrained representations without physics come close per anion;
> - ensemble error bars cover about half of a new anion's data at a nominal 90 %, whereas group-calibrated
>   conformal intervals hold;
> - a Henry-law projection makes predictions thermodynamically consistent, improves tree models, and exposes a
>   learner whose accurate solubilities imply wrong Henry constants.

## What the paper still needs

Must have:

| Gap | What | Depends on | Estimate |
|---|---|---|---|
| M1 | MD rung: step 4.4 features → ladder rung with null test (step 5.1); MD features into the benchmark | Mahameru chain 584183 (to about 27 Dec) | 2–3 days after the runs |
| M2 | Chemprop and CheMeleon baselines (5.2), evaluated with `benchmark/ilco2bench.py evaluate` | GPU cluster (BRIN network) | 2–3 GPU days, 1 day analysis |
| M3 | Final evaluation pass: every main-text number from the benchmark files, same folds and seeds; null bands per level; bootstrap-over-anions intervals for differences; one script `paper/code/make_tables.py` that writes Tables 2–3 and the figure data | M1, M2 | 3–4 days |
| M4 | **Generality** of the null test beyond one target: run the protocol on a second component-based dataset. Without it, "general protocol" is a claim from one case. Options scouted 19 Dec (below): viscosity, with density as a control | decision with the mentor | about 1 week of data work, then the ladder |
| M5 | Related work: search and verify every citation (ML for IL solubility, OOD molecular benchmarks, y-randomisation, group conformal, shape constraints) | – | 3 days |
| M6 | Release: benchmark licence, anonymised code and data link, model cards | licence decision | 1 day |

**M4 options, scouted 19 Dec** (`scripts/scout_ilthermo_targets.py`, `data/curation/second_target_scout.csv`;
ILThermo search listings only, no data values). The counts are points in ILThermo for liquids made of our 62 ions, so
our QM, COSMO-RS and MD features apply unchanged. They are lower bounds, because other spellings of an ion are missed.
CO₂ itself comes out at 12,978 raw points in 114 liquids, including all 110 of ours (12,026 after curation).

| Candidate | Points | Liquids (of our 110) | Anions | Cations | Publications | Reading |
|---|---|---|---|---|---|---|
| **Viscosity** | 13,242 | 142 (100) | 23 | 36 | 510 | best second target: same size as CO₂, all 23 anions, interaction-driven and hard; MD free volume is a classical correlate |
| **Density** | 28,341 | 157 (107) | 23 | 38 | 985 | control target: nearly additive in ion volumes, so atom counts should suffice; the MD density feature would be circular here |
| Heat capacity | 11,014 | 86 (65) | 17 | 24 | 137 | additive like density; fewer anions |
| Electrical conductivity | 4,891 | 104 (76) | 22 | 30 | 176 | smaller; correlates with viscosity |
| Methane solubility | 1,801 | 39 (37) | 15 | 16 | 28 | the only other gas with enough anions; small |
| Hydrogen sulfide | 1,218 | 24 (24) | 8 | 6 | 16 | too few anions for leave-anion-out |
| Other gases (N₂, O₂, H₂, C₂H₆, HFCs, …) | ≤ 700 each | ≤ 24 | ≤ 13 | | | too small |

Recommendation for the mentor discussion: **viscosity as the second target and density as a control**. Both run on
the same ions and folds, and the expected outcome differs: physics features should matter for viscosity, while counts
should be enough for density. Getting them takes downloading about 3,300 ILThermo data sets (1,166 viscosity, 2,179
density) and adapting the CO₂ curation (`scripts/build_curated_dataset.py`): about a week.

Should have:

| Gap | What | Estimate |
|---|---|---|
| S1 | **Done 19 Dec** (`scripts/check_projection_baselines.py`): the gain is not additive to TabPFN; the projected 50/50 average is best (pooled 0.0355, per anion 0.0435, Palomar Spearman 0.87), within fold sensitivity of projected boosting | – |
| S2 | Retrospective active learning: uncertainty picks which anion to add next, against random order (the roadmap's Phase 5 idea; gives a method result on top of the uncertainty study) | 1 week, laptop |
| S3 | Null-test design checks: within-kind against global permutation, number of draws, per-IL vs per-ion features | 1–2 days |

Optional (appendix or drop): ESP extremes, volume and polarisability (step 3.3); [TCB] parameters (step 4.3);
clusters (step 3.6).

## Reviewer questions to prepare for

- **"An application, not ML."** The answer rests on the benchmark, the general null test and the group-shift
  uncertainty results; M4 and S2 make it much stronger.
- **"23 anions are few."** Per-anion paired comparisons, bootstrap intervals over anions, and saying which conclusions
  hold per anion, not only pooled.
- **"The pooled metric is one anion's."** We report both metrics, show nested selection, and show the [Tf2N]
  dependence (it decided between two feature sets).
- **"Baselines untuned."** State the tuning budget per method and keep it equal across methods; TabPFN needs none.
- **"COSMO-RS K_H leaks the target."** K_H is computed without any of our measurements, but COSMO-RS was
  parametrised on experimental data in general. Show its null test and the per-anion split of where it helps and
  where it hurts.
- **"Data quality."** Provenance per point; 711 points excluded by stated rules; the ΔH_sol and Henry-constant
  checks against independent experiments.
