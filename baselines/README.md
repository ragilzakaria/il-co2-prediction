# Modern baselines (roadmap step 5.2)

Do large pretrained or learned representations beat a handful of physics numbers for anions the model
has never seen? Every baseline here uses the same 12,026 rows, the same 23 leave-one-anion-out folds and
the same five seeds (42, 1, 2, 3, 4) as our gradient boosting on the Phase 5 set, ωB97X-D3 + counts +
ln K_H + σ-moments (pooled MAE 0.0368, mean per-anion 0.0462; chosen 2 Dec 2026 by nested selection,
`scripts/check_nested_selection.py`).

This folder is self-contained: copy it to the GPU machine, run there, and copy `results/` back.

| Script | Baseline | Needs a GPU? |
|---|---|---|
| `run_chemprop.py --extra tp` | Chemprop message passing on the cation and anion graphs, with T and ln P only | yes (CPU: hours) |
| `run_chemprop.py --extra phys` | Chemprop graphs + our 42 physics features (the Phase 5 set) | yes |
| `run_chemprop.py --extra tp --foundation chemeleon` | the same from CheMeleon, a pretrained Chemprop model | yes |
| `run_tabpfn.py --features <set>` | TabPFN, a pretrained tabular model, on counts / wb97xd3 / wb97xd3_sigma / phase5 | yes |
| `embed_mlip.py --model <m>`, then `run_embedding_gb.py --emb emb_<m>` | gradient boosting on per-ion embeddings of MACE-OFF23 or MACE-OMOL | no (embedding is quick; GB is CPU) |

`inputs/` comes from `python scripts/export_baseline_inputs.py` in the repository (the rows in the order
of every `paper/data` table, the feature sets, the ion SMILES and r²SCAN-3c geometries: for each ion the
step-3.2 structure that is lowest in the COSMO conductor, the one every QM feature comes from).

## Setup on the GPU machine

```bash
python -m venv .venv && source .venv/bin/activate
# torch for the machine's CUDA version, from https://pytorch.org/get-started/locally/
pip install -r requirements.txt
python -c "import torch; print(torch.cuda.is_available(), torch.cuda.get_device_name(0))"
```

Model weights are downloaded on first use: CheMeleon from Zenodo (into this folder), TabPFN from Hugging
Face (newer versions may ask you to accept the licence and log in), MACE models by mace-torch.

**What we actually run on (15 Dec 2026):** the BRIN GPU cluster (login node `mahoni01`, SLURM), V100 queue
`a1-long` (one 32 GB V100, 10 CPUs, 60 GB, up to 3 days per job; the A100 queues are usually full).
- Environment: Miniforge (26.9.4-2, checksum checked) in `~/ragil_il/miniforge3`, env `~/ragil_il/env` with
  Python 3.11, `torch==2.5.1` from the **cu118** index (the V100 node's driver is CUDA 11.4, too old for cu121
  wheels), then `requirements.txt` (Chemprop 2.2.4, TabPFN 10.4.0, RDKit 2026.9.3, Lightning 2.6.6).
  Swapping cu121 for cu118 wheels afterwards needs `--force-reinstall` of the `nvidia-*-cu11` wheels: the cu11
  and cu12 wheels share `nvidia/*/lib`, so uninstalling the cu12 ones deletes cu11 files.
- The compute nodes have no internet: the TabPFN v2 model (`tabpfn-v2-regressor.ckpt`, sha256 2ab5a07d...0736,
  as on huggingface.co/Prior-Labs/TabPFN-v2-reg, no login needed) is downloaded on the login node into
  `~/ragil_il/tabpfn_models`, and `slurm_gpu.sh` points TabPFN there (`TABPFN_MODEL_CACHE_DIR`, offline).
  CheMeleon's `chemeleon_mp.pt` is copied with this folder.
- `slurm_gpu.sh` runs a list of commands one after another in one GPU job (the queue allows one running GPU
  job per account), one log per command in `results/log_<job>_<n>.txt`.
- Smoke tests passed on a V100 (job 34965): Chemprop 47 s, CheMeleon 82 s, TabPFN 10 s for 2 anions.
- The account may use **one GPU at a time in total** (GrpTRES gres/gpu=1), shared with the mentor's own jobs, so a
  running job of ours blocks theirs. `yield_to_mentor.sh`, started next to our job on the login node, cancels our jobs
  (name `il5.2`) within 30 s when another job of the account needs the GPU. The run scripts skip seeds whose results
  file exists (`--redo` to force), so a cancelled job is resubmitted unchanged and continues where it stopped.

## Run

First the smoke tests (2 anions, tiny settings, a minute or two each), which check the install:

```bash
python run_chemprop.py --smoke
python run_tabpfn.py --smoke
python embed_mlip.py --model mace-off-medium
python run_embedding_gb.py --emb emb_mace-off-medium --smoke
```

Then the full runs (all 23 anions, 5 seeds; write the log next to the results):

```bash
python run_chemprop.py --extra tp 2>&1 | tee results/log_chemprop_tp.txt
python run_chemprop.py --extra phys 2>&1 | tee results/log_chemprop_phys.txt
python run_chemprop.py --extra tp --foundation chemeleon 2>&1 | tee results/log_chemprop_tp_chemeleon.txt
python run_tabpfn.py --features phase5 2>&1 | tee results/log_tabpfn_phase5.txt
python run_tabpfn.py --features counts 2>&1 | tee results/log_tabpfn_counts.txt
python embed_mlip.py --model mace-omol
python run_embedding_gb.py --emb emb_mace-off-medium --pool mean
python run_embedding_gb.py --emb emb_mace-omol --pool mean
```

TabPFN: the training folds have 11,000–12,000 rows. The default keeps a random 10,000 (whole isotherms),
the TabPFN v2 limit. If the installed version is TabPFN-2.5 or later (50,000 rows), also run
`--max-context 0` (every row).

Each run writes `results/<name>__seed<k>.csv` (row, anion, y, pred) and a `.json` with the settings and
per-fold numbers. Then, in the repository:

```bash
python scripts/compare_baselines.py
```

writes `paper/data/baselines_summary.csv` and `baselines_by_anion.csv` (pooled and per-anion MAE, anions
better than our model, Wilcoxon test over anions).

## Checked so far (laptop, no GPU)

- `run_embedding_gb.py` fed our own per-ion physics descriptors as the "embedding" (+ counts) reproduces
  our model exactly: rerun 4 Dec on the new inputs, pooled MAE 0.03774 (seed 42), identical predictions
  (largest difference 5e-7) to our gradient boosting on wB97X-D3 + σ with the same column order. In the
  export's column order our model gives 0.0382: the column order alone moves the pooled MAE by 0.0005
  (ties between equally good splits), about the seed spread. ln K_H is per IL, not per ion, so this route
  cannot carry the Phase 5 set; compare embeddings with the Phase 5 reference with that in mind.
- `compare_baselines.py` reads the runs, checks the row order against `paper/data`, and compares.
- The Chemprop, TabPFN and MACE calls were checked against the current source of each package
  (Chemprop: the targets and extra descriptors are taken from the first component, so they sit on the
  cation; x(CO₂) is not rescaled, so the validation loss and the predictions are on one scale).
- CPU smoke runs (30 Nov; `--smoke`: folds [BF4] and [MeSO3], seed 42; torch 2.15, chemprop 2.2.4,
  tabpfn 10.3, mace-torch 0.3.17). They only show that each pipeline runs end to end; the numbers are not
  results (3 epochs, reduced context):
  - Chemprop `--extra phys`, 3 epochs: MAE 0.052 ([BF4]) and 0.091 ([MeSO3]). The best checkpoint is
    reloaded with `weights_only=False` (our own file; torch's default refuses chemprop's metric objects).
  - TabPFN v2, context 2,000 rows: 0.028 and 0.075, but 68 min for the two folds on the CPU, so the full
    run needs the GPU. The default model of current `tabpfn` is gated (licence accepted at ux.priorlabs.ai,
    then `TABPFN_TOKEN`), so the script uses v2 unless `--version latest`. On a CPU above 1,000 rows,
    `TABPFN_ALLOW_CPU_LARGE_DATASET=1` must be set before `tabpfn` is imported (the script does this).
  - MACE-OFF23 medium embeddings of all 62 ions in seconds (`results/emb_mace-off-medium.csv`);
    MACE-OFF23 has no boron, so [BF4] and [TCB] get no embedding (left missing for gradient boosting).
  - CheMeleon weights (`chemeleon_mp.pt`, 34.9 MB, Zenodo 15460715): the download stalled on the first
    try; the script now writes to a `.part` file with a 60 s timeout, and `curl -C -` resumes it.
- **Inputs re-exported** (4 Dec) after the QM features moved to the step-3.2 structures chosen in the
  COSMO conductor and the Phase 5 set gained ln K_H (see `docs/ROADMAP.md`). Checked: rows identical to
  the previous export and to `paper/data`; the `phase5` columns equal what our model uses; only the 24
  ωB97X-D3 and σ columns changed. 48 of the 62 geometries are a re-optimised CREST conformer (largest
  change [OMPYR], radius of gyration +23 %). `chemprop --extra phys` and the TabPFN default now use
  `phase5` (42 columns); `wb97xd3_sigma` stays in `feature_sets.json` for comparison. MACE-OFF23 medium
  embeddings recomputed from the new geometries (60 of 62 ions; no boron). `inputs/` is still not
  committed (regenerate it with the script).
- **MACE-OFF23 medium, full run** (14 Dec, laptop, from the 4 Dec embeddings; `results/log_gbemb_mace-off-medium.txt`):
  pooled MAE over 5 seeds, mean (per anion): `--pool mean` 0.0564 (0.0589), `--pool mean --counts` 0.0585 (0.0569),
  `--pool mean --pca 16` 0.0527 (0.0522), `--pool sum` 0.0494 (0.0477); our Phase 5 model 0.0368 (0.0462). [BF4] and
  [TCB] have no embedding (no boron in MACE-OFF23); without them `--pool sum` is 0.0403 per anion against our 0.0458.
- **MACE-OMOL** (14 Dec): embeddings computed on the Mahameru login node (conda env `~/mace_env`, Python 3.11, torch
  2.15 CPU, mace-torch 0.3.17; the cluster's Python 3.10 module lacks ctypes), 62 of 62 ions in 1 min
  (`results/log_embed_mace-omol.txt`). Checked: the energies and descriptors change with the charge passed in, and
  each anion is lowest at -1. 3,072 descriptors per ion, so boosting used `--pca 16` (at most 22 training anions per
  fold, so `--pca` above 22 fails): `--pool mean --pca 16` 0.0405 (0.0487), `--pool sum --pca 16` 0.0492 (0.0540);
  MACE-OFF23 `--pool sum --pca 16` 0.0546 (0.0531).

## Fairness notes

- **Combined with our features** (14 Dec): `run_embedding_gb.py --set phase5` puts the embeddings next to our
  Phase 5 set; `--emb none --set phase5` runs our set alone and reproduces the reference seed by seed (`gb_phase5`).
  Phase 5 + MACE-OMOL mean, 16 components: 0.0384 pooled, 0.0461 per anion (p 0.94); sum: 0.0403 / 0.0496. No gain.
  A 50/50 average of the two separate models' predictions: 0.0360 pooled, 0.0445 per anion, 13 of 23 better, p 0.23.
- No hyperparameter is tuned on the held-out anions. Chemprop uses its defaults (3 message-passing
  steps, 300 hidden, one 300-unit output layer) with early stopping on held-out training ILs; TabPFN and
  gradient boosting use their defaults.
- MACE-OFF23 was trained on neutral molecules and has no charge input, so its ion embeddings are out of
  domain; MACE-OMOL was trained on OMol25 (which contains ions) and gets the charge.
