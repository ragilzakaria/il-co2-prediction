"""Step 5.2 baseline: TabPFN, a pretrained tabular foundation model (in-context learning, no training),
on the same feature sets and leave-one-anion-out folds as our gradient boosting.

Each fold, the training anions are the context and the held-out anion is predicted. The training folds
have about 11,000-12,000 rows; TabPFN v2 was pretrained on up to 10,000, so by default the context is a
random 10,000 rows (drawn by whole isotherm, i.e. IL and temperature; --max-context 0 uses every row with
ignore_pretraining_limits=True, which needs a large GPU and newer TabPFN versions handle better).

Feature sets (--features, from inputs/feature_sets.json; pressure enters as ln P):
  counts           T, P + element counts                       -> tabpfn_counts
  wb97xd3          + wB97X-D3 ion descriptors                    -> tabpfn_wb97xd3
  wb97xd3_sigma    + COSMO-RS sigma-moments                      -> tabpfn_wb97xd3_sigma
  phase5           + COSMO-RS ln K_H and sigma-moments (the Phase 5 set) -> tabpfn_phase5

--version v2 (default) is TabPFN v2 (Hollmann et al. 2025, Nature), whose weights download freely on first
use. --version latest uses the newest model of the installed package (TabPFN-2.5 and later), which first
needs a one-time licence acceptance: log in at https://ux.priorlabs.ai, accept the licence, and export
TABPFN_TOKEN=<your API key>. The seed changes the context subsample and TabPFN's own ensemble randomness.

Output: results/tabpfn_<features>__seed<k>.csv (row, anion, y, pred)

Run:
    python run_tabpfn.py --smoke
    python run_tabpfn.py --features phase5
    python run_tabpfn.py --features counts
"""
import os
import time

import numpy as np

from common import folds, load, parser, save, done


def context(df, tr, n, seed):
    """Up to n training rows, drawn by whole isotherm (IL, T) so curves stay intact; all if n == 0."""
    if not n or len(tr) <= n:
        return tr
    rng = np.random.default_rng(seed)
    sets = df.set_key.iloc[tr].to_numpy()
    keep, total = [], 0
    for s in rng.permutation(np.unique(sets)):
        idx = tr[sets == s]
        if total + len(idx) > n:
            continue
        keep.append(idx)
        total += len(idx)
    return np.sort(np.concatenate(keep))


def main():
    p = parser(__doc__.splitlines()[0])
    p.add_argument("--features", default="phase5")
    p.add_argument("--max-context", type=int, default=10000)
    p.add_argument("--estimators", type=int, default=8, help="TabPFN n_estimators (its ensemble size)")
    p.add_argument("--version", choices=["v2", "latest"], default="v2")
    a = p.parse_args()

    import torch
    device = "cuda" if torch.cuda.is_available() else "cpu"
    if device == "cpu":  # TabPFN refuses > 1000 rows on a CPU unless told; fine for a smoke test, slow otherwise
        os.environ.setdefault("TABPFN_ALLOW_CPU_LARGE_DATASET", "1")
    # (TabPFN reads its settings when imported, so the CPU switch above must come first)
    from tabpfn import TabPFNRegressor
    from tabpfn.constants import ModelVersion

    df, sets = load()
    df["lnP"] = np.log(df.Pressure_kPa)
    df["set_key"] = df.IL + "|" + df.Temperature_K.round(0).astype(str)
    cols = [c if c != "Pressure_kPa" else "lnP" for c in sets[a.features]]
    name = f"tabpfn{'' if a.version == 'v2' else '_latest'}_{a.features}"
    if a.smoke:
        a.only, a.seeds, a.max_context, name = ["[BF4]", "[MeSO3]"], a.seeds[:1], 2000, name + "_smoke"
    X, y = df[cols].to_numpy(np.float32), df.y.to_numpy(float)
    print(f"{name}: {len(cols)} features, context up to {a.max_context or 'all'} rows, device {device}", flush=True)

    for seed in a.seeds:
        if done(name, seed) and not (a.redo or a.smoke):
            print(f"{name} seed {seed}: already done, skipped", flush=True)
            continue
        t0, oof, info = time.time(), np.full(len(df), np.nan), {"columns": cols, "folds": {}}
        for anion, tr, te in folds(df, a.only):
            ctx = context(df, tr, a.max_context, seed)
            kw = dict(n_estimators=a.estimators, random_state=seed, device=device,
                      ignore_pretraining_limits=len(ctx) > 10000)
            m = (TabPFNRegressor.create_default_for_version(ModelVersion.V2, **kw) if a.version == "v2"
                 else TabPFNRegressor(**kw))
            m.fit(X[ctx], y[ctx])
            oof[te] = np.concatenate([m.predict(X[te[i:i + 2000]]) for i in range(0, len(te), 2000)])
            err = np.abs(oof[te] - y[te]).mean()
            info["folds"][anion] = dict(mae=float(err), n_context=len(ctx))
            print(f"  seed {seed} {anion:10s} MAE {err:.4f}  context {len(ctx)}  [{time.time() - t0:5.0f} s]",
                  flush=True)
        info.update(vars(a))
        save(name, seed, df, oof, info, t0)


if __name__ == "__main__":
    main()
