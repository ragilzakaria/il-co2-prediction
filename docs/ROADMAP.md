# Research roadmap: CO₂ solubility in ionic liquids

Last updated: 26 November 2026. Time estimates are rough and assume HPC queue times like today's.

## The goal in one sentence

Predict CO₂ solubility in ionic liquids, **including liquids the model has never seen**, from computed properties of the ions and the liquid. Validate every computed number against the literature, and turn the workflow into a reusable QM → MD → ML pipeline for BRIN's computational chemistry team.

## The big picture

```
Phase 0  Thesis + clean-up             DONE
Phase 1  Fix the thesis-level data     DONE       → honest baseline (paper v1 numbers)
Phase 2  Choose and validate methods   NOW        → documented QM protocol
Phase 3  New QM descriptors            next       → physical descriptors for all ions and pairs
Phase 4  Molecular dynamics            parallel   → bulk-liquid properties and features
Phase 5  ML v2                         after 3–4  → feature ladder, modern baselines, uncertainty, benchmark
Phase 6  Paper + pipeline              end        → publication and pipeline handed to BRIN
```

Phase 1 is done; Phase 2 is under way. Phase 4 can start during Phase 3.

---

## Phase 0: done (thesis and November clean-up)

- Thesis Random Forest: R² = 0.986 on a random split, but about 0.94 when whole ionic liquids are held out, and about 0.83 when whole anions are held out.
- Problems found and documented:
  - the descriptor parser read the wrong lines
  - six ions were built from the wrong SMILES
  - [PF6] broke apart during its optimisation
  - the random train/test split was optimistic
- Referenced dataset: 12,297 points from NIST ILThermo, with a citation for every point.
- Literature reference set: 518 published computed values (`data/literature_reference/`).
- Repo restructured, ORCA working on the laptop and on Mahameru.

## Phase 1: fix the thesis-level data (now, about 1 week)

Goal: an **honest baseline**, using the same model type as the thesis but with correct inputs and honest validation.

| Step | What | Who | Status |
|---|---|---|---|
| 1.1 | Rerun the 9 broken ions | ORCA (laptop + HPC) | **done** 25 Nov |
| 1.2 | Re-extract descriptors; literature check | Claude | **done**: anion HOMO rank ρ = 0.82 (thesis −0.25) |
| 1.3 | Rebuild the training table with corrected descriptors | Claude | **done**: `final_referenced_model_dataset_r2scan3c.csv` |
| 1.4 | Retrain with leave-IL-out and leave-anion-out validation; compare thesis descriptors, corrected descriptors, and T + P only | Claude (laptop) | **done** 25 Nov: `scripts/compare_descriptor_sets.py`, `paper/data/descriptor_comparison.csv` |
| 1.5 | Update the manuscript with the honest numbers | Claude + you | **done** 25 Nov (d5a7281); rawdata.xlsx source identified and all dataset DOIs verified 26 Nov (`data/README.md`) |

**Decision point A:** do the DFT descriptors beat T + P alone for unseen anions? If they barely do, that motivates Phase 3: better, more physical descriptors.

**Answer (25 Nov 2026), leave-anion-out R², mean of 5 folds (Random Forest / gradient boosting):**

| Features | R² |
|---|---|
| T + P only | 0.78 / 0.80 |
| + thesis DFT descriptors | 0.81 / 0.86 (unstable across folds, SD ≈ 0.1) |
| + corrected DFT descriptors | **0.89 / 0.91** (stable, SD ≈ 0.02–0.03) |
| + atom counts only (no QM) | 0.88 / 0.90 |
| + corrected DFT + atom counts | 0.89 / 0.91 |

- The corrections matter: the corrected descriptors beat the thesis ones by 0.05–0.08 and are far more stable across folds.
- The isolated-ion DFT descriptors are **no better than simple atom counts.** At this level they mostly encode ion size and identity.
- **Conclusion: go ahead with Phase 3 and Phase 4.** Getting beyond atom counts needs liquid-level physics: COSMO-RS, ion-pair and anion–CO₂ binding, and MD.

**Update (26 Nov 2026), on the curated dataset** (12,026 points, 110 ILs; rebuilt from the raw ILThermo records, inconsistent publications removed, atom counts from the corrected structures):

| Features | R² |
|---|---|
| T + P only | 0.77 / 0.80 |
| + thesis DFT descriptors | 0.84 / 0.89 (SD 0.07–0.11) |
| + corrected DFT descriptors | **0.90 / 0.93** (SD ≈ 0.02) |
| + atom counts only (no QM) | 0.87 / 0.91 |
| + corrected DFT + atom counts | 0.89 / 0.92 |

- On the clean data the corrected descriptors are **slightly better than atom counts** (better in 4 of 5 folds for both models, by 0.02 on average). The conclusion stands: the gain from isolated-ion DFT is small, and Phases 3–4 are still the way forward.

## Phase 2: choose and validate the QM method (now, about 1–2 weeks)

Goal: a QM protocol that is **proven** against high-level references before it is used on everything.

| Step | What | Check against | Status |
|---|---|---|---|
| 2.1 | Ion-pair benchmark: 66 published structures, r²SCAN-3c and ωB97X-D3/def2-TZVPD (± counterpoise) | CCSD(T) values from Karu 2018 and IL-2013. Target: mean absolute deviation < 5 kJ/mol | **done** 26 Nov: `calculations/benchmark_ion_pairs/RESULTS.md` |
| 2.2 | Test parallel ORCA on Mahameru (`openmpi4/4.1.4`, `%pal`) | speed-up versus one core | **done** 26 Nov: 3.6–3.8× on 4 cores, 11–13× on 16 |
| 2.3 | Anion orbitals with diffuse functions (ωB97X-D3/def2-TZVPD single points) | published ionisation energies (rank order) | **done** 26 Nov: anion rank correlation 0.96 (r²SCAN-3c 0.82) |
| 2.4 | Write the protocol down (`docs/QM_PROTOCOL.md`) | — | **done** 26 Nov |

**Decision point B:** which method to use for energies and for orbitals.

**Answer (26 Nov 2026): r²SCAN-3c geometries and frequencies, ωB97X-D3/def2-TZVPD single points for energies and orbitals, no counterpoise.** Mean absolute deviation from CCSD(T) over the 66 ion pairs, kJ/mol:

| Method | All 66 | Without [Cl]⁻ | [Cl]⁻ only | Time per pair |
|---|---|---|---|---|
| r²SCAN-3c | 6.0 | 4.1 | 17.9 | ~2 min |
| ωB97X-D3/def2-TZVPD | **3.7** | **3.0** | 8.2 | ~30 min |
| ωB97X-D3/def2-TZVPD + counterpoise | 4.0 | 3.2 | 9.0 | more runs |

- ωB97X-D3/def2-TZVPD meets the target for every anion; counterpoise does not help, so it is dropped.
- r²SCAN-3c is about 35 times cheaper and good enough for geometries, but overbinds chloride by 12–33 kJ/mol.
- All methods rank the pairs almost like the reference (rank correlation 0.98–0.99).
- Not yet tested: r²SCAN-3c geometries instead of the published ones, and the sulfate, phosphate, carboxylate and nitrate anions of the training set.

## Phase 3: new QM descriptors (about 3–5 weeks, HPC)

Goal: replace the 236 sparse atom-count features with a **small set of physical descriptors**.

| Step | What | Gives |
|---|---|---|
| 3.1 | CREST/GFN2-xTB conformer search for all 84 ions (and new candidate ions) | realistic lowest-energy structures |
| 3.2 | r²SCAN-3c optimisation and frequencies of the lowest conformers | geometries, confirmed minima |
| 3.3 | Single points with the method chosen in Phase 2 | HOMO/LUMO, ESP extremes, molecular volume, dipole, polarisability |
| 3.4 | COSMO-RS (openCOSMO-RS in ORCA) | σ-profiles → σ-moments (compact features), plus COSMO-RS CO₂ Henry constants as a physics baseline |
| 3.5 | Ion pairs and anion–CO₂ complexes for the 109 training pairs | cation–anion and anion–CO₂ binding energies |
| 3.6 | *Optional:* clusters of 2–4 ion pairs, with and without CO₂, for a few representative liquids (e.g. [BMIM][PF6], [BMIM][Tf2N], [BMPYR][Tf2N] and one poorly predicted liquid). Start from MD snapshots (Phase 4) or CREST cluster searches; r²SCAN-3c optimisation, then single points with the Phase 2 method. | how much binding energies and orbitals change from an isolated pair towards the liquid; a check on whether ion-pair descriptors are good enough |

Every step is checked against `data/literature_reference/` before its results are used.

### Levels of description, from cheap to realistic

| Level | System | Tool | Status |
|---|---|---|---|
| 1 | Isolated ion, gas phase | ORCA | done (thesis) |
| 2 | Ion pair (+ CO₂) | ORCA | Phases 2.1 and 3.5 |
| 3 | Clusters of 2–4 ion pairs (+ CO₂) | ORCA | Phase 3.6, optional |
| 4–5 | Continuum solvent; COSMO-RS (liquid-phase activity, CO₂ Henry constants) | ORCA / openCOSMO-RS | Phase 3.4 |
| 6 | Bulk liquid, periodic box, finite temperature | GROMACS (classical MD) | Phase 4 |
| 6b | Small periodic boxes with ab initio MD, to check the force field | CP2K | optional |

## Phase 4: molecular dynamics (about 1–2 months; can start during Phase 3)

Goal: properties of the **bulk liquid**, because solubility is a liquid property, not an isolated-ion property.

| Step | What | Check against |
|---|---|---|
| 4.1 | Force-field set-up (CL&P, or polarisable CL&Pol) for 3 benchmark liquids: [BMIM][PF6], [BMIM][BF4], [BMIM][Tf2N] | experimental and Doherty 2017 densities and viscosities |
| 4.2 | CO₂ Henry constants from free-energy calculations | Kerlé 2017 (28 bar for [BMIM][Tf2N] at 300 K) and experiment |
| 4.3 | Extend to the liquids the model predicts worst (from the per-IL errors in Phase 1) | experiment |
| 4.4 | MD features for ML: free volume, CO₂ coordination, radial distribution functions | — |

GROMACS 2023.3 is installed on Mahameru. Still to check: whether GPU nodes are available to your account.

## Phase 5: ML v2 (after Phases 3–4, about 2 months)

Goal: a result that holds beyond this one dataset: which kinds of physical information let a model generalise to ions it has never seen, tested against strong modern baselines.

**Core model**
- Features: physical QM, COSMO-RS and MD descriptors, plus T and P.
- Validation: leave-IL-out and leave-anion-out only, with errors reported per family.
- Models: Gaussian-process and boosted-tree ensembles that give **error bars**.
- Physics: solubility rises with pressure and follows Henry's law at low pressure.
- **Training-range check:** flag any new ion whose descriptors lie outside the range of the training ions (tree models cannot extrapolate; [MDEGSO4] with the ωB97X-D3 LUMO is the worked example).
- **Active learning:** the model's uncertainty picks the next ions to compute (Phases 3–4), and the results go back into the model.

**5.1 Feature ladder with null tests.** Every feature level, from cheap to expensive (atom counts → r²SCAN-3c ions → ωB97X-D3 ions → COSMO-RS σ-moments and K_H → ion pairs and anion–CO₂ complexes → MD), is compared on the same leave-anion-out folds, each against its own shuffled-feature null band and over several seeds (`check_descriptor_noise.py`, `check_cosmors_feature.py`, `check_sigma_moments_feature.py`, `check_seed_spread.py` are the first instances). Written up as a general protocol: does a feature carry physical information, or does it only identify the ion?

**5.2 Modern baselines** on the same folds:
- graph neural networks on the cation and anion graphs (Chemprop or a similar message-passing model);
- pretrained molecular representations (embeddings from a pretrained molecular model, and from a machine-learned interatomic potential such as MACE-OFF);
- a tabular foundation model (TabPFN) on the same feature sets;
- the question: do large pretrained representations beat a handful of physics numbers for unseen anions?

**5.3 Uncertainty that holds for new anions.** Calibrated intervals under group shift (conformal prediction with anion-grouped calibration, compared with the GP and ensemble error bars); report coverage per held-out anion, and whether high uncertainty flags the anions that are actually predicted badly.

**5.4 Physics in the model, not only in the features.** Constraints that hold by construction (solubility monotone in pressure, Henry's-law limit at low pressure, sensible temperature dependence); compare constrained and unconstrained models on held-out anions, including whether the constraints help most where data are scarce.

**5.5 Benchmark release.** The curated dataset (12,026 points, 110 ILs, verified source per point) with fixed split files (point-wise, leave-IL-, leave-cation-, leave-anion-out), every feature level as a ready table, the null-test code, and baseline results. If time allows, widen it with other ILThermo properties or gases measured on the same ILs (for example N₂, CH₄ or H₂ solubility, density, viscosity), so the conclusions are tested on more than one target.

## Phase 6: paper and pipeline

- **Paper:** the honest-validation story (Phase 1), the protocol validated against CCSD(T) (Phase 2), physical descriptors and MD (Phases 3–4), and the feature ladder, baselines, uncertainty and benchmark (Phase 5). Framed around the general question (what information lets a model generalise to unseen components), with CO₂ in ionic liquids as the worked case.
- **Pipeline** (internship track 2): the `scripts/` and job templates become a documented QM → MD → ML pipeline for BRIN's computational chemistry team.

---

## Where things stand (30 Nov 2026)

- **Phase 1 done** (25 Nov): all 9 ions fixed, descriptors re-extracted, corrected training table built, grouped comparison run (decision A answered), manuscript updated.
- **Phase 2.1 done** (26 Nov): ion-pair benchmark finished (HPC job 575850); decision B answered. Protocol drafted in `docs/QM_PROTOCOL.md`.
- Frequency checks for [N1,8,8,8], [P6,6,6,14] and [oleyl-MIM] done on Mahameru (batch02): all 83 computed ions are verified minima.
- **Phase 2 done** (26 Nov, job 576022): parallel ORCA works with `openmpi4/4.1.4` (11–13× on 16 cores); ωB97X-D3/def2-TZVPD single points of all 83 ions (`data/processed/dft_descriptors_wb97xd3.csv`). Anion −HOMO against published ionisation energies: rank correlation 0.96 (r²SCAN-3c 0.82), every anion HOMO bound; cations 0.77 at both levels (weak test: four imidazolium IEs within 0.03 eV). Protocol finished in `docs/QM_PROTOCOL.md`.
- ωB97X-D3 descriptors in the model (`scripts/compare_orbital_levels.py`, `scripts/check_descriptor_noise.py --add-wb97xd3`; leave-one-anion-out MAE in x(CO₂)): gradient boosting 0.0509 (counts), 0.0455 (r²SCAN-3c), **0.0444** (ωB97X-D3); random forest 0.0603, 0.0561, 0.0520. The oxyanion penalty is gone ([MeSO4] +0.035 → +0.009, [TFA] +0.027 → +0.009, now inside the noise band), but they do not become better than noise. Better than noise: [Tf2N], [BETA], [NfO], [PF6], [FSA]. One anion much worse: [MDEGSO4] (+0.008 → +0.107). Cause (`scripts/check_anion_lumo.py`): its ωB97X-D3 LUMO is the lowest of all anions, outside the training range, so the trees treat it like the high-solubility fluorinated anions; the anion LUMO with a diffuse basis mostly follows anion size. Dropping the anion LUMO and gap makes the pooled error worse (0.0468; [PF6], [Tf2N] and [FSA] lose most of their gain, [TFA] is worse than noise again), so all 10 ωB97X-D3 descriptors are kept and Phase 5 needs a training-range check for new ions (`docs/QM_PROTOCOL.md` section 6).
- **Step 3.2 done for 81 ions** (job 577189, 30 Nov 15:50 – 1 Dec 02:21, 10.5 h; `calculations/conformers_r2scan3c/selected.tsv`, lowest structures in `outputs/<ion>.best.xyz`, ORCA logs not in git). All 393 optimisations converged and all 81 frequency runs are minima, except one soft CF₃ rotation in [TFA] (−6.6 cm⁻¹, ignored). A CREST conformer beat the current structure for 66 ions; by more than 1 kcal/mol for 33 (largest: hea −17.7, oleyl_mMIM −13.5, C12PhSO3 −9.3, thma −9.0, he −8.1). [BMIM] −1.01 kcal/mol, as in the laptop test. No ion changed its bonds (bond graphs identical). **Chain folding:** 12 ions got more than 10 % more compact (radius of gyration of the heavy atoms): long chains fold back in the gas phase (oleyl_mMIM end-to-end 18.3 → 8.9 Å, [NMIM] and [DMIM] −31 %, C12PhSO3 −25 %, [C12MIM] −23 %). That is intramolecular dispersion, which in the liquid is replaced by contact with neighbours, so the gas-phase minimum may be the wrong structure for σ-moments and ion pairs; to be checked against Palomar 2011 COSMO-RS Henry constants before the ion-pair rerun. The 33 changed ions are in 68 of the 133 ion-pair systems (66 pairs, 2 CO₂ complexes). CREST 576440 timed out on 30 Nov 23:20 with [N1,8,8,8] (3,867 conformers, last improvements 0.73, 0.35, 0.11 kcal/mol) and [P6,6,6,14] (1,984 conformers, last improvements 0.26, 0.47 kcal/mol) unfinished; ensembles in `~/_scratch/crest_576440/` on Mahameru. Not rerun: the remaining CREST gains (0.1–0.5 kcal/mol at GFN2-xTB) are far below the 1–17 kcal/mol by which r²SCAN-3c re-ranks the conformers, and a fresh 3-day search would likely time out again. The partial ensembles were copied to `calculations/conformers_crest/outputs/` and go through the same step 3.2 recipe (current structure + 5 lowest CREST conformers, here within 0.44 and 1.03 kcal/mol): **job 577489**, submitted 1 Dec 09:40 to the same folder (the 393 finished optimisations and 81 frequencies are skipped; 12 optimisations of 80 and 101 atoms, then 2 frequency runs; the first `selected.tsv` kept as `selected_577189.tsv`). **Done** 1 Dec 14:50 (10:52 start, 4 h): all 12 converged, both lowest structures are minima (no imaginary frequency), bonds unchanged. All CREST candidates lie far below the current structure and within about 1 kcal/mol of each other ([N1,8,8,8] −12.1 to −13.2, best c3 −13.21; [P6,6,6,14] −6.4 to −7.8, best c2 −7.80 kcal/mol), so the truncated search costs little. Both fold like the other long chains (radius of gyration −17 % and −23 %; largest heavy-atom distance 15.9 → 11.7 and 20.3 → 13.5 Å). Step 3.2 now covers all 83 ions; neither cation is in the 110 dataset pairs.
- **Conformer choice checked against experiment** (1 Dec, `scripts/check_conformer_cosmors.py`; tables `calculations/cosmors/conformer_check_*.csv`). For the 62 dataset ions, every converged step-3.2 candidate (290) got the ORCA COSMO step (laptop, 4 h), and three choices of one structure per ion went through the same openCOSMO-RS [C+A] Henry-constant calculation: A the current structures (reproduces step 3.4 to 0.001 %), B the gas-phase r²SCAN-3c lowest, C the lowest BP86 energy in the COSMO conductor (the usual COSMO-RS convention; BP86 has no dispersion, so folding is not rewarded). **The choice hardly matters for K_H:** against Palomar 2011 (18 ILs) the spread of ln(model/exp) is 0.200 (A), 0.205 (B), 0.193 (C), Spearman 0.886 for all three (COSMOtherm 0.212); against the dataset P/x (54 ILs) 0.263, 0.257, 0.254. The largest single shift is [HOC2MIM][BF4] 25.0 → 22.5 MPa (exp 11.0). The too-steep chain-length trend of [Cₙmim][Tf2N] (K_H of [DMIM] / [EMIM]: 0.53 in all three, exp 0.86, COSMOtherm 0.78) is therefore not a conformer problem. σ-moments move little (median change 0.3–0.7 % for area, M2, M3; Mdon 3–5 %). **C keeps the extended structure for the most-folded dataset ions** ([DMIM], [NMIM], [MDEGSO4], [HOC3MIM], [DEPO4]: the gas-phase winners are 1–4 kcal/mol higher in the conductor), so B's largest area losses (−7 % [MDEGSO4], −4 % [NMIM]) disappear (largest under C: thma −4 %). The strongly folded ions (oleyl_mMIM, C12MIM, C12PhSO3, hea, he) are candidate ions, not in the dataset. **Decided (1 Dec): C is the structure set of all QM features.** Under C, 15 dataset ions get a structure more than 1 kcal/mol lower in the conductor, in 29 of the 110 ion pairs (no CO₂ complex), against 68 systems under B. Applied: `check_conformer_cosmors.py adopt` writes `calculations/conformers_r2scan3c/selected_cosmo.tsv` and copies the chosen COSMO files to `calculations/cosmors/cosmo/`; `sigma_moments.csv` and `henry.csv` rebuilt from them (Palomar: spread 0.19, Spearman 0.89). ωB97X-D3 ion single points on the C structures: `make_ion_singlepoints.py --structures cosmo` → `calculations/ions_wb97xd3_cosmo/` (62 ions), **job 577644**. Ion-pair rerun of the 29 pairs (`make_ion_pairs.py --geometries cosmo --dest calculations/ion_pairs_cosmo`, list in `pairs.txt`, 726 starts; default mode checked to reproduce the first run's starts): **job 577645**, after 577644 (`afterany`, so only one of our jobs runs at a time); estimated 15–17 h. **Interim model retest** (σ and K_H from C, ωB97X-D3 still on the old structures, so the cation features mix two structure sets; `check_seed_spread.py`, 5 seeds, result kept out of `paper/data/` until 577644 is back): wB97X-D3 + σ 0.0376 → **0.0393** (seed SD 0.0005), counts + σ 0.0384 → 0.0390, wB97X-D3 + K_H 0.0422 → 0.0433, wB97X-D3 + K_H + σ 0.0377 → 0.0373; counts and wB97X-D3 alone unchanged. Per anion (same set, 5 seeds) almost all of it is the [Tf2N] fold (4,104 rows, 0.0319 → 0.0348), where most of the changed cations sit; 12 anions improve slightly. The structure choice stays as decided: it was made on physical grounds and checked against published Henry constants, and switching back because of test-fold MAE would select on the test data. Final numbers after the ωB97X-D3 single points; then rerun the downstream tests (physics law, conformal, monotonic). Not included: the direct r²SCAN-3c path for N-donor pairs (9 of the 29 and others lost 30–90 % of their GFN2-xTB starts in the first run), which would about double the run. Paper: state that the search for these two cations was cut at the 72 h limit, with the last improvements above.
- Step 3.2 job ready: `scripts/make_conformer_reopt.py` + `calculations/conformers_r2scan3c/submit.sh` (r²SCAN-3c optimisation of the current structure and up to 5 CREST conformers per ion, keep the lowest, frequencies). Tested locally on [BMIM] with a short CREST run: a CREST conformer came out 1.0 kcal/mol below the current structure. **Job 577189, running since 30 Nov 15:50,** for the 81 ions with CREST results (393 optimisations: the current structure plus up to 5 conformers per ion, median 27 atoms, estimated about 15 h on 16 cores, then 81 frequency runs); [P6,6,6,14] and [N1,8,8,8] follow when CREST job 576440 is back. CREST outputs copied to `calculations/conformers_crest/outputs/` (130 MB, not in git). Conformer procedure in `docs/QM_PROTOCOL.md` section 2.
- Per-IL errors on the curated set (`scripts/per_il_errors.py`, 26 Nov; tables `paper/data/per_*_errors_curated.csv`, figure `images/checks/per_il_errors.png`). Gradient boosting, MAE in x(CO₂): leave-one-IL-out 0.024 (counts) and 0.025 (DFT + counts); leave-one-anion-out 0.051 and 0.046. A new anion doubles the error. Null test (`scripts/check_descriptor_noise.py`: the same descriptors shuffled among the ions, 20 times) shows that adding *any* 10 ion-level numbers makes new-anion predictions worse on average (MAE 0.059 against 0.051 for counts), while the real r²SCAN-3c descriptors make them better (0.046, better than all 20 shuffles). Per anion, the real gain lies outside the shuffled range for [Tf2N], [BETA], [TCB], [DCA], [NfO] and [methide]; for the small oxyanions ([MeSO4], [NO3], [MeSO3], [DEPO4]) the descriptors behave like random numbers (no information, not real harm), except [TFA], which is really worse. With ωB97X-D3 orbitals (bullet above) the [TFA] and oxyanion penalty disappears. Worst single ILs ([BBIM][MeSO3], [BMIM][NfO], [HOC2MIM][TFA], [HOC3MIM][NO3]) each come from one publication; error does not follow ion novelty (Spearman |ρ| ≤ 0.15).
- **Step 5.2 baselines prepared** (30 Nov, `baselines/`, for the GPU on the mentor's machine; one Mahameru slot is the mentor's in return): `scripts/export_baseline_inputs.py` writes the rows, folds, feature sets, ion SMILES and r²SCAN-3c geometries; `baselines/run_chemprop.py` (message passing on the cation and anion graphs with T and ln P only, with our 41 physics features, and from the pretrained CheMeleon model), `run_tabpfn.py` (TabPFN on counts, ωB97X-D3 and the Phase 5 set), `embed_mlip.py` + `run_embedding_gb.py` (gradient boosting on MACE-OFF23 and MACE-OMOL ion embeddings), all on the same 23 leave-one-anion-out folds and 5 seeds; `scripts/compare_baselines.py` compares them with our model per anion. Harness check: fed our own descriptors as the "embedding", it reproduces our model (0.0369 against 0.0371). Chemprop, TabPFN and MACE not run yet (no torch on the laptop). How to run: `baselines/README.md`.
- **Step 5.4 first test: monotonic constraints** (30 Nov, `scripts/check_monotonic.py`; tables `paper/data/monotonic_*.csv`). The data obey the physics: within an isotherm 98 % of pressure steps raise x(CO₂) (53 of 8950 drop by more than 0.01, in 13 of 411 sets), and at about the same pressure 98.5 % of temperature steps lower it. The unconstrained model does not: over the 23 held-out anions (seed 42), 41 of 974 predicted isotherms (4 %) drop with pressure and **1457 of 4712 predicted isobars (31 %) rise with temperature** by more than 0.01 (curves over each IL's measured P or T range; for [NfO] 24 of 31). Gradient boosting with sklearn monotonic constraints (P +1, T −1) removes every violation, but costs accuracy over 5 seeds: pooled MAE 0.0376 (none), 0.0389 (T only, +3 %), 0.0415 (P and T, +10 %), 0.0431 (P only, +15 %; it also makes the temperature violations worse, 49 %), worse than none with every seed. Per anion it helps the worst ones ([MDEGSO4] −0.028, [C3F7CO2] −0.017, [methide] −0.013, [NfO] −0.004) and hurts the well-predicted ones ([DMPO4] +0.021, [MeSO4] +0.014, [SCN] +0.011). Reading: the accurate model is physically inconsistent in temperature, and tree-wise constraints are too blunt a fix (each split on P or T is bounded, which limits the P–T interaction trees need). Constraining T only is nearly free (+3 %) and removes the large violation. **Physics-shaped model** (`scripts/check_physics_law.py`, `scripts/co2_fugacity.py`; tables `paper/data/physics_law_*.csv`): law per IL logit x = α ln(f/1 MPa) − h₀ − h₁·1000(1/298.15 − 1/T), α, h₁ > 0, f the Peng–Robinson fugacity of CO₂ (Henry's law with a van 't Hoff term; x rises with f by construction). Fitted to each IL on its own it reaches MAE 0.0184 (0.0208 with P instead of f; with a curvature term 0.0165), and 0.0080 per data set, so most of the misfit is disagreement between publications. Median α 1.13, ΔH_sol −15.5 kJ/mol (IQR −17.3 to −13.6, 102 ILs measured over ≥ 20 K), the size usually reported for CO₂ physisorption in ILs (a direct check against published ΔH values is still to do). Henry constants of the law against Palomar et al. 2011 (17 ILs): rank correlation 0.50, about 1.3× too high (0.48–2.4×; the [DCA] ILs 2× too low): the 3-parameter law is fitted mostly to high-pressure points and is coarse at the low-pressure end. Three ways to predict new anions (leave-one-anion-out): (a) **projection**, i.e. fit the law to the boosting predictions of each new IL at the requested conditions: pooled MAE 0.0385 against 0.0376 over 5 seeds (+2.4 %, worse with every seed), mean per-anion MAE 0.0454 against 0.0456; pressure violations 41 → 0, temperature violations 1457 → 123 of 4712 curves (left only where α ∂ln f/∂T at fixed P outweighs the van 't Hoff term, at high pressure; the law in ln P instead of ln f has none but gives 0.0399). Compare monotonic trees: 0.0415 (+10 %) for zero violations. (b) Parameters learned per IL first, then regressed on descriptors: 0.0445 at best (ridge, random forest, extra trees, GB, GP; small errors in h₀ blow up in x). (c) **Law boosting**, the three parameters learned end to end on the x error (Newton steps per IL, trees on IL descriptors): 0.0414, mean per-anion 0.0516; a scan of 6 settings gave 0.0401–0.0445 (chosen on the test folds, so not used). [NfO] stays at 0.113 with every method: its range is already compressed in what the trees learn from the other anions. **Henry bias fixed with an exactly-Henry law** (same script, law `henry`): f = K_H(T)·x·exp(b x + c x²), ln K_H = h₀ + h₁·1000(1/298.15 − 1/T), solved for x; f rising with x up to x = 0.95 enforced in every fit (all 110 ILs pass). First the check that the data agree with Palomar: f/x of our own points at x < 0.1 and within 3 K gives median ratio 1.00, rank correlation 0.85, so the 1.3× bias came from the logit law's shape. Fitted per IL: MAE 0.0159 (logit 0.0184), per data set 0.0071; ΔH_sol median −13.7 kJ/mol (IQR −14.9 to −12.5, 102 ILs); Henry constants against Palomar et al. 2011: **rank correlation 0.97, median ratio 1.04 (0.87–1.32)**, against 0.50 and 1.30 for the logit law. **Projected onto this law, the boosting model gets better, not worse**: pooled MAE 0.0374 against 0.0376 over 5 seeds (better with all 5; small, about the seed spread), mean per-anion MAE 0.0446 against 0.0456 ([MDEGSO4] 0.088 → 0.083), with no pressure violations and temperature violations 1457 → 120 of 4712 curves. Henry constants predicted for anions the model never saw (the projected K_H of the Palomar ILs, from leave-one-anion-out): rank correlation 0.67, median ratio 1.24 (0.60–1.69), against openCOSMO-RS 0.89 and about 2× (COSMOtherm 1.3×). Reading: a physics law with the right low-pressure limit costs nothing in accuracy, removes the pressure violations and 92 % of the temperature ones, and turns the model's output into interpretable Henry constants and ΔH_sol for new ILs. Next: conformal intervals on the projected model; check ΔH_sol against published values; the remaining 120 temperature violations (fugacity term at high pressure).
- **Step 5.3 first test: conformal intervals for new anions** (30 Nov, `scripts/check_conformal.py`; tables `paper/data/conformal_*.csv`). Gradient boosting on σ-moments + ωB97X-D3 + counts, leave-one-anion-out (centre model MAE 0.0371, the same as the σ-moment test). Each held-out anion gets intervals calibrated only on the other 22, four ways; coverage averaged over anions, target 90 %: usual random-row split conformal **52 %** (21 of 23 anions below 80 %, width 0.06); nested leave-one-anion-out residuals with every row equal 87 % (5 below 80 %); the same with every anion weighted equally (pooled-CDF group conformal, Dunn, Wasserman and Ramdas 2023) **94 %** (1 below 80 %, width 0.24); anion-weighted conformalised quantile regression (Romano et al. 2019) **94 %** (3 below 80 %, width 0.23). The uncalibrated 5–95 % quantile models cover only 50 %. So the textbook recipe badly over-promises for unseen anions, and calibrating over anions fixes the average, but the price is wide intervals (about 0.24 in x(CO₂)) that are too wide for most anions (coverage 1.0) and too narrow for a few: [NfO] 56–58 %, [MeSO3] 79–83 %, [TCB] 77–82 %, [MDEGSO4] 81 % (97 % with CQR). Width as a warning: the CQR width ranks the anions by error better than chance (Spearman 0.48 with per-anion MAE, p 0.02; constant-width intervals 0.20), but [NfO], the worst anion, gets only the 5th widest band. **Anion-adaptive intervals** (same script and run): (1) Distance of an anion to the training anions in descriptor space hardly tracks its error (Spearman 0.48 with one nearest neighbour, 0.15 with three; [NfO] does not look unusual), so it was not used. (2) Jackknife+ over anions (Barber et al. 2021; the 22 nested models, so the band widens where they disagree): 94.7 %, no better than fixed width, and [NfO] unchanged at 56 %. The nested models all agree on [NfO] (spread 0.01) and are all wrong the same way: they compress its range (true 0.09–0.90, predicted 0.10–0.74). Model disagreement does not see this kind of error. (3) Scores scaled by μ(1−μ) + 0.01: the leave-one-anion-out error divided by μ(1−μ) is nearly constant (0.20–0.29) from x = 0.02 to 0.8 while the error grows eightfold, the spread of a bounded mole fraction (form chosen after seeing the first-run residuals; no fitted parameter). Coverage 92.7 % averaged over anions (98.7 % over rows), width tracks per-anion error (Spearman 0.60, p 0.002, against 0.20 for fixed width and 0.48 for CQR), low-solubility anions get narrower bands (0.12 against 0.20) and the badly predicted ones wider (0.35 against 0.24); [TCB] 77 → 100 %, [MeSO3] 83 → 90 %, [MDEGSO4] 81 → 98 %, [NfO] 56 → 65 %. It fails where the prediction is near zero: [HSO4] (3 points, predicted about 0.02, measured about 0.05) gets 0 %, so the floor 0.01 is too small; mean width 0.28 against 0.24. (4) Floor chosen by nested calibration (`scaled_tuned`: from 0.005–0.1 by leave-one-anion-out over the 22 calibration anions only, lowest interval score): at 90 % it picks 0.1 in 18 of 23 folds (0.05 in 4, 0.02 in 1). Coverage 92.4 % over anions, **narrowest bands of all calibrated methods** (0.218 against 0.239 fixed width), and the **best interval (Winkler) score** (Gneiting and Raftery 2007; 0.285 against 0.307 fixed width, 0.293 CQR, 0.319 floor 0.01), better than fixed width for 20 of 23 anions; width still follows error (Spearman 0.45). The larger floor gives back part of the gain on the hard anions ([TCB] 92 %, [MDEGSO4] 87 %, [MeSO3] 85 %, [NfO] 58 %) and does not rescue [HSO4] (1 of 3 points): no calibration anion has a near-zero prediction that misses by 0.04, so nothing in the data asks for a larger floor. At 80 % all methods are within 0.217–0.235 interval score, the scaled ones best. Reading for the paper: calibrating over anions is what matters (52 → 94 % coverage); scaling by μ(1−μ) then moves width from easy to hard anions at no cost; model disagreement and descriptor distance do not flag the anions that are wrong ([NfO] is confidently compressed). Fits cached with `--cache` (re-analysis in seconds). Next: compare with GP and ensemble error bars, and repeat on the step-3.2 features.
- Step 3.4 started (27 Nov): openCOSMO-RS from ORCA 6.1.1 works (`scripts/cosmors_henry.py`; the COSMO step on the laptop, the short openCOSMORS step on the Mahameru login node). CO₂ Henry constants at 25 °C for all 110 training pairs (`calculations/cosmors/henry.csv`). Against Palomar et al. 2011 (18 ILs): rank correlation with experiment 0.89 (COSMOtherm 0.87), same scatter, but about twice too high (COSMOtherm 1.3×). Against P/x of the dataset at low pressure and 293–303 K: rank correlation 0.86 for the 54 ILs with at least 5 points, again about 2× too high. Its temperature dependence has the wrong sign, so only 25 °C values are used. **K_H as a model feature** (`scripts/check_cosmors_feature.py`, gradient boosting, leave-one-anion-out): counts 0.0509 → **0.0428** with ln K_H, ωB97X-D3 0.0444 → **0.0422**; both better than all shuffled-K_H draws (means 0.0521 and 0.0463). One COSMO-RS number per IL helps new anions as much as the ten ωB97X-D3 descriptors, and still adds on top of them; it also fixes most of the [MDEGSO4] problem (0.140 → 0.119). Worse than noise: the small oxyanions [MeSO4], [MeSO3], [NO3] (details in `docs/QM_PROTOCOL.md` section 4). **σ-moments** (7 per ion, `scripts/cosmors_sigma_moments.py`, `scripts/check_sigma_moments_feature.py`): counts 0.0509 → **0.0380**, ωB97X-D3 0.0444 → **0.0371**, ωB97X-D3 + K_H 0.0422 → 0.0377, all better than every shuffled draw; the best QM features so far. Over 5 seeds (`scripts/check_seed_spread.py`, spread 0.0003–0.0007): ωB97X-D3 + σ 0.0376, counts + σ 0.0384 (ωB97X-D3 better with every seed, by about 2 %), and K_H adds nothing on top of σ. Feature choice for Phase 5: σ-moments + ωB97X-D3 + counts; K_H stays a physics baseline. [MDEGSO4] 0.140 → 0.089; [TFA] worse on every base. Next: rerun on the step-3.2 conformers.
- **Step 3.5 first pass done** (30 Nov, jobs 576441, 576612, 576613; `calculations/ion_pairs/results/README.md`): interaction energies for 131 of 133 systems (110 pairs, 21 of 23 anion–CO₂ complexes), ωB97X-D3/def2-TZVPD on r²SCAN-3c structures. Against DLPNO-CCSD(T)/CBS (Karu 2018, 16 pairs): MAD 3.0 kJ/mol, rank correlation 0.97; against CCSD(T)/CBS (IL-2013, 3 pairs) MAD 1.9. **Problem found:** GFN2-xTB pulls CO₂ onto O and N donor anions (O–C 1.6–1.8 Å, bent CO₂), so the bonding check throws out most starts for the sulfates, sulfonates, phosphates, [HSO4], [TOS], [DCA], [C(CN)3] and [SCN] (all of them for [DCA] and [DEPO4]), and for some N-donor ion pairs; the survivors can be unrepresentative ([MeSO3]⁻·CO₂ −8.2 kJ/mol against about −30 for the other sulfonates; the two largest CCSD(T) deviations, [BMIM][C(CN)3] −10.2 and [C4PY][SCN] +8.8, are such systems). Fix (job 577160, 30 Nov, done in 5 h): `pipeline.py prepare-direct` optimises every dropped start of the 10 CO₂ complexes in `calculations/ion_pairs/direct.txt` directly with r²SCAN-3c (142 runs), select-b takes the lowest of all stage-B structures and redoes stage C when it changes. r²SCAN-3c kept the bonding of all 142 starts. **All 133 systems now have interaction energies**: [MeSO3]⁻·CO₂ −8.2 → −37.4 kJ/mol, the other sulfates, sulfonates and [DMPO4] 4–6 kJ/mol lower, [DEPO4]⁻·CO₂ −41.8 and [DCA]⁻·CO₂ −26.7 for the first time; the anion families now form smooth trends (sulfates and sulfonates −34 to −37, phosphates −40 to −42, fluorinated anions −16 to −28; table in `calculations/ion_pairs/results/README.md`). **Checked against published values (2 Dec):** Indarto & Palgunadi 2012 (MP2/6-311+G(d), counterpoise, relaxed monomers; [BF4], [PF6], [DMPO4], [DEPO4]): their method on our geometries reproduces their numbers to 0.6–1.4 kJ/mol, our ωB97X-D3 counterpoise E_int is within 0.8–1.0 kJ/mol of DLPNO-CCSD(T)/aug-cc-pVTZ (3 complexes; [DEPO4] did not finish in job 577653's 12 h), and the published MP2 values are 7–9 kJ/mol too weak because of the small basis (`scripts/check_anion_co2_reference.py`, table in `calculations/ion_pairs/results/README.md`). The earlier "Sudha & Khanna 2009" reference could not be found; Bhargava & Balasubramanian 2007 (8 of our anions, DFT) is not accessible through BRIN. The N-donor ion pairs wait for the selective rerun after step 3.2.
- Step 3.5 job ready and tested (27 Nov): `scripts/make_ion_pairs.py` + `calculations/ion_pairs/` (110 ion pairs, 23 anion–CO₂ complexes; GFN2-xTB from about 22 starts, r²SCAN-3c on the 3 lowest distinct, ωB97X-D3 single points). Laptop test on [EMIM][BF4], [EMIM][DCA] and [BF4]⁻·CO₂ (`calculations/ion_pairs/test_laptop/README.md`): −378.2 and −363.0 kJ/mol against CCSD(T) −378.7 and −368.2. The test found a bug in the duplicate check (three copies of one structure went to r²SCAN-3c, giving −371.7 for [EMIM][BF4]); fixed and confirmed. Submitted 27 Nov as job 576441 (short partition, 23 h; resubmit until done, finished runs are skipped). Started 27 Nov 16:44; stage A (2,940 GFN2-xTB runs) took 4.5 h; stage B has 359 r²SCAN-3c optimisations (1.6–5 h each for 53–66 atoms; about 23–32 h on 16 cores in all), then 359 single points. Continuations 576612 (`--dependency=afterany:576441`) and 576613 (`afterany:576612`) queued, for the rest of stage B and stage C (359 ωB97X-D3 single points, roughly 30 h). No stage B for [DCA]⁻·CO₂ and [DEPO4]⁻·CO₂: every GFN2-xTB start bonded the CO₂ to the anion (N–C 1.64 Å, O–C 1.78 Å, O–C–O 141–146°), probably GFN2-xTB overbinding; rerun both at r²SCAN-3c from the starts in the selective rerun. It starts from the current ion structures, not the CREST conformers. **After step 3.2:** list the ions whose re-optimised conformer is noticeably different (more than about 1 kcal/mol lower, or another chain shape), rerun only the pairs and CO₂ complexes containing them (`scripts/make_ion_pairs.py --geometries reopt --only ...`), and report how much the interaction energies change.
- **Step 3.1 status (30 Nov):** CREST 576440 finished 73 more ions (77 of 83). [P6,6,6,14] and [N1,8,8,8] are still running (limit 30 Nov 23:20). [Tf2N], [FSA], [BETA] and [methide] stopped at once: CREST's topology check flagged their GFN2-xTB pre-optimisation, but every bond is intact (S–N and S–O 0.04–0.06 Å shorter), so they were rerun with `--noreftopo` (job 577140, `jobs_noreftopo.txt`; `submit.sh` now takes another job list through `JOBS`): all four done in 17 min, one conformer each ([Tf2N] trans, C–S–S–C −171°, as before; the cis form was not kept). 81 of 83 ions done.
- Step 3.1 running: CREST 576149 (26 Nov 17:44, ends at the 23 h limit on 27 Nov 16:44): 4 of 83 ions done after 19 h; the rest needs about 45 h. The follow-up job keeps the same CREST settings (one search depth for all ions) and moves to the 3-day partition medium-small (finished ions are skipped). Submitted as 576440 with `--dependency=afterany:576149`; 576149 timed out on 27 Nov 16:44 with 4 of 83 ions done, and 576440 waits for a free job slot (the ion-pair job took the other one), likely 28 Nov. The ion-pair job (3.5) can use the other slot once 576212 ends. CREST 3.0.2 conformer search of all 83 ions, `calculations/conformers_crest/` (`scripts/make_conformer_search.py`). ORCA's GOAT was tried first and dropped: about 5 h on one core for [BMIM].

## Working rules

1. Validate every computed output against `data/literature_reference/` before using it.
2. New QM protocols go in their own folders under `calculations/`. Never overwrite `data/raw/` or `data/thesis/`.
3. HPC account limits: at most 2 running and 4 submitted jobs. Pack many small runs into one job.
4. Run frequencies of ions above about 30 atoms on Mahameru; the macOS ORCA crashes on them.
5. Commit after each finished step, so the repo always shows where things stand.

## Who does what

- **You:** submit and monitor HPC jobs, copy results between the laptop and the HPC, make the decisions (A, B, and what goes in the paper), and agree priorities with your mentor and supervisor.
- **Claude:** writes the inputs, scripts and job files; checks and analyses the results; updates the data, the manuscript and the repo.
