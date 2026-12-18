# CO₂ solubility in ionic liquids: a benchmark for unseen ions

The task: predict the mole fraction of CO₂ dissolved in an ionic liquid (IL) from its two ions, the
temperature and the pressure. The hard part is doing it for an ion the model has never seen. A random
split of the points hides this, because almost every IL in the test set is also in the training set.

**At a glance**
- **Data:** 12,026 measurements in 110 ILs, made from 39 cations and 23 anions (62 ions). They span
  228–450 K, 0.01 kPa–105 MPa, and x(CO₂) from 3·10⁻⁶ to 0.90.
- **Sources:** 411 NIST ILThermo data sets from 167 publications (2001–2025). Every point keeps its
  ILThermo set id and its publication, with a checked DOI.
- **Main task:** leave-one-anion-out, 23 folds. The primary metric is the pooled mean absolute error (MAE)
  in x(CO₂); the MAE averaged over the 23 anions is reported next to it.
- **Features:** nine ready feature levels, from atom counts up to DFT, COSMO-RS and ion-pair energies.
  Features from molecular dynamics will be added when they are finished.
- **Reference results:** gradient boosting on every level and every split, and modern baselines (TabPFN,
  MACE embeddings) on the main task.

## Files

| File | Contents |
|---|---|
| `points.csv` | One row per measurement, in a fixed order (`row` 0 … 12,025): IL, cation, anion, `T_K`, `P_kPa`, `x_CO2`, and where the point comes from (below) |
| `ions.csv`, `ions/*.xyz` | The 62 ions: name, SMILES, charge, the r²SCAN-3c geometry every computed feature comes from, and the per-ion features |
| `ils.csv` | The 110 ILs: number of points and the per-IL features |
| `feature_sets.json` | The feature levels (column lists in a fixed order), the kind of every column (`state`, `cation`, `anion`, `il`) and the column groups for the null test |
| `splits.csv` | The fold of every row for each of the five splits |
| `ilco2bench.py` | Loader, folds, evaluation, comparison and null test (numpy, pandas, scikit-learn, scipy) |
| `results/` | Reference results (below) |

## What a data point is

`x_CO2` is the mole fraction of CO₂ in the IL-rich liquid phase. Points reported in other units were
converted with the molar masses of the ions: molality (892 points), mole ratio (91), mass ratio (12) and
weight fraction (10). `original_unit` keeps the reported unit.

`P_kPa` is the total pressure for 11,729 points and the CO₂ partial pressure for 297 (`pressure_kind`).
`solubility_uncertainty` is filled where the publication reported one (6,799 points).

**Where each point comes from:**
- `set_id` is the ILThermo data set.
- `ref_citation` and `ref_doi` give the publication. Every DOI was checked against Crossref.
- `exp_method` is the measuring method as ILThermo records it.

**How the data were curated** (rules in `scripts/build_curated_dataset.py` of the project):
- Only binary CO₂ + IL systems are kept, and only compositions of the IL-rich liquid.
- Points with x(CO₂) ≥ 0.95 are dropped, since they belong to the CO₂-rich phase.
- Repeated rows are dropped. A point republished in a later paper is kept once, from the earlier paper.
- Three publications (150 points) disagreed with the consensus of other groups and were removed after a
  check by hand.
- In all, 711 points were excluded, each with its reason.

**Known imbalance:**
- 82 % of the points are imidazolium ILs.
- [Tf2N] alone has 4,104 points.
- Five anions occur in only one IL, and [HSO4] has only 3 points.
- This is why the MAE averaged over anions is reported next to the pooled MAE.

## Features

Every feature is per ion, per IL or per state point.

| Columns | Per | What it is |
|---|---|---|
| `T_K`, `P_kPa` | point | temperature, pressure |
| `<side>_num_<El>` | ion | atom counts of the ion (the elements that occur: B C F H N O P S) |
| `<side>_r2scan3c_*` | ion | r²SCAN-3c (ORCA 6): total energy, HOMO, LUMO, gap (Eh), dipole moment (D) |
| `<side>_wb97xd3_*` | ion | the same quantities from ωB97X-D3/def2-TZVPD single points on the r²SCAN-3c structures |
| `<side>_sig_*` | ion | COSMO σ-moments (BP86/def2-TZVPD, CPCM; ORCA 6.1.1): cavity area (Å²) and volume (Å³), M2, M3, M4, hydrogen-bond acceptor and donor moments (σ in e/nm², threshold 0.85) |
| `anion_E_co2_kJmol` | anion | anion–CO₂ interaction energy, ωB97X-D3/def2-TZVPD |
| `lnKH_cosmors` | IL | ln of the CO₂ Henry constant in MPa at 25 °C from openCOSMO-RS |
| `E_pair_kJmol` | IL | cation–anion interaction energy of the ion pair, ωB97X-D3/def2-TZVPD |

`<side>` is `cation` or `anion`. `ilco2bench.table()` joins the ion and IL columns onto the points.

**The levels** (`python ilco2bench.py levels`):

| Level | Columns | Contents |
|---|---|---|
| `counts` | 17 | T, P and the atom counts of both ions |
| `counts_KH` | 18 | counts + ln K_H |
| `counts_sigma` | 31 | counts + σ-moments |
| `r2scan3c` | 27 | T, P, r²SCAN-3c descriptors and counts |
| `wb97xd3` | 27 | T, P, ωB97X-D3 descriptors and counts |
| `wb97xd3_KH` | 28 | wb97xd3 + ln K_H |
| `wb97xd3_sigma` | 41 | wb97xd3 + σ-moments |
| `phase5` | 42 | wb97xd3 + ln K_H + σ-moments (our main set) |
| `phase5_ionpair` | 44 | phase5 + the two interaction energies |

**A caution about these features.** With only 23 anions, any per-ion feature also works as a label for its
ion. A model can therefore improve just by telling the anions apart, without learning anything physical.
The null test below checks for this.

## Splits

| Split | Folds | Held out together | Averaged over |
|---|---|---|---|
| `leave_one_anion_out` (**main**) | 23 | every IL of one anion; fold k is the k-th anion in alphabetical order | anions |
| `leave_anion_out_5fold` | 5 | groups of anions | anions |
| `leave_cation_out_5fold` | 5 | groups of cations | cations |
| `leave_IL_out_5fold` | 5 | groups of ILs | ILs |
| `pointwise_5fold` | 5 | random points (shuffled, seed 42) | ILs |

The 5-fold group splits come from scikit-learn's `GroupKFold`, and the random split from `KFold`. They
are stored in `splits.csv`, so they don't change with the scikit-learn version.

`pointwise_5fold` is there for comparison with earlier work only. Nearly every test IL is also in its
training folds, so it greatly overstates how well a model does on a new IL (see the results below).

## Metrics

- **Primary:** the pooled MAE of x(CO₂) over all 12,026 out-of-fold predictions.
- **Also reported:** RMSE, R², and the MAE averaged over the held-out groups. In the averaged MAE, every
  anion counts the same, so [HSO4] weighs as much as [Tf2N].
- **Comparing two models on the main split:**
  - compare their MAE anion by anion, and count the anions where each is better;
  - test the 23 paired values with a Wilcoxon signed-rank test (`ilco2bench.compare`).
- **Seeds:** if the model is random, report the mean over at least 5 seeds. Our reference model's pooled MAE
  varies by about 0.0003 between seeds, which is as large as many feature effects.

## The null test

Does a feature carry physical information, or does it only label the ion? To find out, refit with that
feature given to the wrong ions:
- Each cation gets the values of another cation, and each anion those of another anion.
- An IL-level feature is permuted among the ILs.
- Each ion keeps one consistent, wrong value, so the model can still tell the ions apart. It just can't use
  the physics.

Repeat this over several permutations. A real feature should do clearly better than this null band.

```bash
python ilco2bench.py null --level phase5 --shuffle sigma --draws 10
```

`--shuffle` takes a column group from `feature_sets.json`: `counts`, `r2scan3c`, `wb97xd3`, `sigma`,
`lnKH`, `E_pair`, `E_co2` or `ionpair`. In Python, `ilco2bench.null_table(level, shuffle, seed)` returns
the shuffled feature table.

## Using it

```python
import pandas as pd
import ilco2bench as b

X, y, t = b.load("phase5")                    # features, x(CO2), the full point table
for train, test in b.folds("leave_one_anion_out"):
    ...                                       # row positions; fit on train, predict test

pred = b.cross_val_predict(lambda: MyModel(), "phase5", "leave_one_anion_out")
print(b.evaluate(pred, "leave_one_anion_out"))
ref = pd.read_csv("results/gb_loao_predictions_seed42.csv")      # our reference, one column per level
print(b.compare(pred, ref, ref_column="phase5"))
```

A model that does not use our features, such as a graph network on the SMILES, takes the SMILES from
`ions.csv` and the folds from `splits.csv`. It then writes one prediction per row:

```bash
python ilco2bench.py evaluate my_predictions.csv --split leave_one_anion_out \
    --against results/gb_loao_predictions_seed42.csv:phase5
```

A predictions file has the columns `row` and `pred`, with every row exactly once. An optional `fold` column
is checked against the split.

## Reference results

**Reference model:** gradient boosting (scikit-learn `HistGradientBoostingRegressor`, 500 iterations,
learning rate 0.05; `ilco2bench.reference_model`). MAE is in x(CO₂).
- **Main split:** mean ± standard deviation over 5 seeds (42, 1–4).
- **Other splits:** seed 42.

| Level | Leave-one-anion-out, pooled | per anion | Anion 5-fold | Cation 5-fold | IL 5-fold | Pointwise |
|---|---|---|---|---|---|---|
| `counts` | 0.0506 ± 0.0003 | 0.0441 | 0.0494 | 0.0285 | 0.0255 | 0.0145 |
| `counts_KH` | 0.0429 ± 0.0003 | 0.0442 | 0.0396 | 0.0293 | 0.0289 | 0.0143 |
| `counts_sigma` | 0.0390 ± 0.0004 | **0.0437** | 0.0376 | 0.0273 | 0.0262 | 0.0141 |
| `r2scan3c` | 0.0454 ± 0.0003 | 0.0454 | 0.0444 | 0.0269 | 0.0262 | 0.0139 |
| `wb97xd3` | 0.0438 ± 0.0002 | 0.0503 | 0.0451 | 0.0276 | 0.0260 | 0.0141 |
| `wb97xd3_KH` | 0.0425 ± 0.0004 | 0.0481 | 0.0435 | 0.0280 | 0.0278 | 0.0140 |
| `wb97xd3_sigma` | 0.0386 ± 0.0004 | 0.0456 | 0.0396 | 0.0263 | 0.0264 | 0.0139 |
| `phase5` | **0.0368 ± 0.0003** | 0.0462 | 0.0377 | 0.0266 | 0.0274 | 0.0140 |
| `phase5_ionpair` | 0.0394 ± 0.0002 | 0.0499 | 0.0402 | 0.0265 | 0.0283 | 0.0139 |

**How to read the table:**
- **New anions are the hard case.** Every level reaches about 0.014 on the random split. On unseen anions
  the error is 2.6–3.6 times larger, and new cations or ILs fall in between (0.025–0.029). A random split
  says little about new chemistry.
- **The two metrics rank the levels differently.** Pooled, the σ-moments give the largest single step, and
  `phase5` is best.
- **Averaged per anion, atom counts alone (0.0441) beat every DFT level without σ-moments.** The DFT gains
  come mostly from the anions with many points, which is why both numbers are reported.
- **Adding the ion-pair energies makes the model worse,** both pooled and per anion.

**Modern baselines on the main split** (5 seeds, from step 5.2 of the project; `results/modern_*.csv`).
The last two columns compare each one with gradient boosting on `phase5`, anion by anion:

| Model | Pooled MAE | Per anion | Anions better | Wilcoxon p |
|---|---|---|---|---|
| TabPFN v2, `phase5` features | 0.0378 ± 0.0008 | **0.0422** | 15 of 23 | 0.16 |
| TabPFN v2, `wb97xd3_sigma` features | 0.0383 ± 0.0006 | 0.0423 | 15 | 0.16 |
| TabPFN v2, `counts` | 0.0453 ± 0.0022 | 0.0505 | 12 | 0.64 |
| Boosting on MACE-OMOL embeddings (mean, 16 principal components) + `phase5` | 0.0384 ± 0.0003 | 0.0461 | 13 | 0.94 |
| Boosting on MACE-OMOL embeddings alone (with T, P) | 0.0405 ± 0.0002 | 0.0487 | 12 | 0.99 |
| Boosting on MACE-OFF embeddings (summed) | 0.0494 ± 0.0006 | 0.0478 | 12 | 0.80 |

The embeddings are computed on the same r²SCAN-3c geometries. Chemprop (from SMILES, with and without our
features) and CheMeleon are still running and will be added.

**Reference files in `results/`:**
- `reference_gb.csv`: every run, by level, split and seed.
- `reference_gb_summary.csv`: the table above.
- `gb_loao_predictions_seed42.csv`: out-of-fold predictions on the main split, one column per level, to
  compare against with `compare` or `--against`.

## Rebuilding

Everything here is written by `scripts/make_benchmark.py` in the project repository. It checks that:
- every level's feature matrix equals, value for value, the one used for our published results;
- the row order matches those results;
- no group is split across folds;
- the reference model reproduces the published leave-one-anion-out MAE of each level, seed by seed.

## Sources and citation

- **Measurements:** NIST ILThermo (Dong et al., *J. Chem. Eng. Data* **52**, 1151 (2007),
  [10.1021/je700171f](https://doi.org/10.1021/je700171f)) and the original publication of each point
  (`ref_doi`). Please cite the publications of the data you use.
- **Computed features:**
  - this work;
  - ORCA (Neese, *WIREs Comput. Mol. Sci.* **12**, e1606 (2022),
    [10.1002/wcms.1606](https://doi.org/10.1002/wcms.1606));
  - r²SCAN-3c (Grimme et al., *J. Chem. Phys.* **154**, 064103 (2021),
    [10.1063/5.0040021](https://doi.org/10.1063/5.0040021)).
- **Licence:** not yet chosen; to be set before the public release.
