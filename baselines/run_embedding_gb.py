"""Step 5.2 baseline, part 2: gradient boosting on pretrained per-ion embeddings (from embed_mlip.py),
with the settings and leave-one-anion-out folds of our physics-feature model (HistGradientBoosting,
500 iterations, learning rate 0.05), so the only difference is the ion representation.

Features: T, P, the cation and anion embeddings (--pool mean or sum), optionally reduced by PCA to --pca
components per ion kind (fitted each fold on the training ions only), optionally + element counts.
--set phase5 puts the embeddings next to a feature set of ours from inputs/feature_sets.json (which includes
T and P), to test whether the two kinds of features combine; --emb none runs that set alone, as a check
that this script reproduces our reference model.
Ions the MLIP could not embed (NaN) are left missing; HistGradientBoosting handles that natively.
CPU only (scikit-learn).

Output: results/gbemb_<model>_<pool>[_pca<k>][_counts]__seed<s>.csv

Run:
    python run_embedding_gb.py --emb emb_mace-off-medium --pool mean
    python run_embedding_gb.py --emb emb_mace-off-medium --pool mean --pca 16
    python run_embedding_gb.py --emb emb_mace-omol --pool mean --pca 16 --set phase5
    python run_embedding_gb.py --emb none --set phase5
"""
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingRegressor

from common import RESULTS, folds, load, parser, save


def side_features(df, emb, side, train_ions, k):
    E = emb.loc[sorted(df[side].unique())]
    if k:  # ions without an embedding (NaN rows) stay NaN
        ok = E.notna().all(1)
        fit = E.loc[sorted(train_ions)]
        pca = PCA(k, random_state=0).fit(fit[fit.notna().all(1)].to_numpy())
        Z = pd.DataFrame(np.nan, index=E.index, columns=range(k))
        Z.loc[ok] = pca.transform(E[ok].to_numpy())
        E = Z
    return E.loc[df[side]].to_numpy(float)


def _fold(task):
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    a, seed, anion, tr, te, df, emb = task
    X = np.hstack([df[a.base_cols].to_numpy(float)]
                  + ([side_features(df, emb, s, df[s].iloc[tr].unique(), a.pca) for s in ("cation", "anion")]
                     if emb is not None else [])
                  + ([df[a.count_cols].to_numpy(float)] if a.counts else []))
    m = HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, random_state=seed).fit(X[tr], df.y.iloc[tr])
    return seed, te, m.predict(X[te])


def main():
    p = parser(__doc__.splitlines()[0])
    p.add_argument("--emb", required=True, help="file name in results/ without .csv, e.g. emb_mace-off-medium;"
                   " 'none' for no embedding (with --set)")
    p.add_argument("--set", help="feature set from inputs/feature_sets.json to add, e.g. phase5")
    p.add_argument("--pool", choices=["mean", "sum"], default="mean")
    p.add_argument("--pca", type=int, default=0)
    p.add_argument("--counts", action="store_true")
    p.add_argument("--workers", type=int, default=7)
    a = p.parse_args()

    df, sets = load()
    a.count_cols = [c for c in sets["counts"] if c not in ("Temperature_K", "Pressure_kPa")]
    a.base_cols = sets[a.set] if a.set else ["Temperature_K", "Pressure_kPa"]
    assert a.base_cols[:2] == ["Temperature_K", "Pressure_kPa"]
    if a.emb == "none":
        assert a.set and not (a.pca or a.counts), "--emb none needs --set and no --pca/--counts"
        emb, name, dims = None, f"gb_{a.set}", 0
    else:
        raw = pd.read_csv(os.path.join(RESULTS, f"{a.emb}.csv")).set_index("ion")
        emb = raw[[c for c in raw.columns if c.startswith(a.pool + "_")]]
        emb = emb.loc[:, emb.std() > 0]
        dims = int(emb.shape[1])
        name = f"gb{a.emb[len('emb'):] if a.emb.startswith('emb') else a.emb}_{a.pool}" \
            + (f"_pca{a.pca}" if a.pca else "") + ("_counts" if a.counts else "") \
            + (f"_{a.set}" if a.set else "")
    if a.smoke:
        a.only, a.seeds, name = ["[BF4]", "[MeSO3]"], a.seeds[:1], name + "_smoke"
    print(f"{name}: {len(a.base_cols)} base columns, {dims} embedding dimensions per ion", flush=True)
    t0 = time.time()
    tasks = [(a, s, an, tr, te, df, emb) for s in a.seeds for an, tr, te in folds(df, a.only)]
    oof = {s: np.full(len(df), np.nan) for s in a.seeds}
    with ProcessPoolExecutor(a.workers) as ex:
        for seed, te, pred in ex.map(_fold, tasks):
            oof[seed][te] = pred
    for s in a.seeds:
        save(name, s, df, oof[s], {"emb": a.emb, "pool": a.pool, "pca": a.pca, "counts": a.counts,
                                   "set": a.set, "dims": dims}, t0)


if __name__ == "__main__":
    main()
