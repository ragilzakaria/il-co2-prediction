"""CO2 solubility in ionic liquids: benchmark loader, fixed splits, evaluation and null test.

Needs numpy, pandas, scikit-learn and scipy only. Reads the files next to this module (see README.md):
points.csv (one row per measurement), ions.csv and ils.csv (features per ion and per ionic liquid),
feature_sets.json (the feature levels), splits.csv (the fixed folds).

Python:
    import ilco2bench as b
    X, y, t = b.load("phase5")                      # features, x(CO2), full point table
    pred = b.cross_val_predict(b.reference_model, "phase5", "leave_one_anion_out")
    print(b.evaluate(pred, "leave_one_anion_out"))  # pooled MAE, RMSE, R2, mean per-anion MAE

Command line:
    python ilco2bench.py levels
    python ilco2bench.py evaluate preds.csv [--split leave_one_anion_out] [--column pred] [--against ref.csv:col]
    python ilco2bench.py reference [--level phase5] [--split leave_one_anion_out] [--seed 42] [--out preds.csv]
    python ilco2bench.py null --level phase5 --shuffle sigma [--split leave_one_anion_out] [--draws 5]

A predictions file has one row per point: columns row (0 ... N-1, the row of points.csv) and pred (or the
column given by --column); an optional fold column must match the split.
"""
import argparse
import json
import os
from functools import lru_cache

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SPLITS = ("leave_one_anion_out", "leave_anion_out_5fold", "leave_cation_out_5fold", "leave_IL_out_5fold",
          "pointwise_5fold")
GROUP_OF = {"leave_one_anion_out": "anion", "leave_anion_out_5fold": "anion", "leave_cation_out_5fold": "cation",
            "leave_IL_out_5fold": "IL", "pointwise_5fold": "IL"}
ION_INFO = ["ion", "kind", "name", "smiles", "charge", "n_atoms", "xyz"]
IL_INFO = ["IL", "cation", "anion", "n_points"]
TARGET = "x_CO2"


def _path(name):
    return os.path.join(HERE, name)


def _csv(name):
    """Read a benchmark table; round_trip parsing gives back the stored floats exactly."""
    return pd.read_csv(_path(name), float_precision="round_trip")


@lru_cache(maxsize=None)
def meta():
    with open(_path("feature_sets.json")) as f:
        return json.load(f)


def levels():
    return list(meta()["levels"])


@lru_cache(maxsize=None)
def points():
    """The measurements, one row per point, in the fixed row order (row = 0 ... N-1)."""
    p = _csv("points.csv")
    assert (p.row.to_numpy() == np.arange(len(p))).all(), "points.csv must be in row order"
    return p


@lru_cache(maxsize=None)
def table():
    """points.csv with every feature column joined: cation_<x> and anion_<x> from ions.csv, the IL columns from
    ils.csv. Ion columns that are empty for one kind (such as E_co2 for cations) are left out."""
    p = points()
    ions = _csv("ions.csv").set_index("ion")
    ils = _csv("ils.csv").set_index("IL")
    desc = [c for c in ions.columns if c not in ION_INFO]
    parts = [p]
    for side in ("cation", "anion"):
        d = ions.loc[p[side], desc].reset_index(drop=True)
        d = d.loc[:, d.notna().any()]
        d.columns = [f"{side}_{c}" for c in d.columns]
        parts.append(d)
    parts.append(ils.loc[p.IL, [c for c in ils.columns if c not in IL_INFO]].reset_index(drop=True))
    return pd.concat(parts, axis=1)


def columns(level):
    try:
        return meta()["levels"][level]["columns"]
    except KeyError:
        raise KeyError(f"unknown level {level!r}; levels: {', '.join(levels())}") from None


def load(level):
    """X (feature columns of the level, in their fixed order), y = x(CO2), and the full point table."""
    t = table()
    return t[columns(level)], t[TARGET], t


@lru_cache(maxsize=None)
def _splits():
    s = _csv("splits.csv")
    assert (s.row.to_numpy() == np.arange(len(s))).all()
    return s


def folds(split):
    """List of (train rows, test rows) for the split; fold k holds the rows with fold id k."""
    if split not in SPLITS:
        raise KeyError(f"unknown split {split!r}; splits: {', '.join(SPLITS)}")
    f = _splits()[split].to_numpy()
    return [(np.flatnonzero(f != k), np.flatnonzero(f == k)) for k in np.unique(f)]


def reference_model(seed=42):
    """Our reference model: gradient boosting (scikit-learn HistGradientBoostingRegressor, 500 iterations, learning
    rate 0.05). Early stopping is on for training sets over 10,000 rows, so the seed changes the result."""
    from sklearn.ensemble import HistGradientBoostingRegressor
    return HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, random_state=seed)


def cross_val_predict(make_model, level, split, X=None):
    """Out-of-fold predictions: for every fold, make_model() is fitted on the other folds and predicts this one.
    X overrides the feature table (for example a null table)."""
    X = (load(level)[0] if X is None else X).to_numpy(float)
    y = points()[TARGET].to_numpy(float)
    pred = np.full(len(y), np.nan)
    for tr, te in folds(split):
        pred[te] = make_model().fit(X[tr], y[tr]).predict(X[te])
    return pred


def _as_array(pred, split=None, column="pred"):
    if isinstance(pred, pd.DataFrame):
        n = len(points())
        rows = pred["row"].to_numpy()
        if len(rows) != n or not (np.sort(rows) == np.arange(n)).all():
            raise ValueError(f"predictions must have every row 0 ... {n - 1} exactly once")
        pred = pred.set_index("row").sort_index()
        if split is not None and "fold" in pred:
            if not (pred["fold"].to_numpy() == _splits()[split].to_numpy()).all():
                raise ValueError(f"the fold column does not match split {split}")
        pred = pred[column]
    pred = np.asarray(pred, float)
    if pred.shape != (len(points()),) or not np.isfinite(pred).all():
        raise ValueError("need one finite prediction per point")
    return pred


def evaluate(pred, split=None, by=None, column="pred"):
    """Pooled MAE, RMSE and R2 of x(CO2), and the MAE averaged over groups (anions for the anion splits, cations
    for leave-cation-out, ILs otherwise, or by= given). pred: array in row order, or a DataFrame with row and pred."""
    pred = _as_array(pred, split, column)
    p = points()
    y = p[TARGET].to_numpy(float)
    err = pred - y
    by = by or GROUP_OF.get(split, "anion")
    g = pd.Series(np.abs(err)).groupby(p[by].to_numpy()).mean()
    return {"split": split, "n": len(y), "MAE": float(np.abs(err).mean()), "RMSE": float(np.sqrt((err ** 2).mean())),
            "R2": float(1 - (err ** 2).sum() / ((y - y.mean()) ** 2).sum()), "group": by, "n_groups": len(g),
            "mean_group_MAE": float(g.mean()), "worst_groups": g.sort_values(ascending=False).head(3).round(4).to_dict()}


def per_group_mae(pred, by="anion", column="pred"):
    pred = _as_array(pred, None, column)
    p = points()
    return pd.Series(np.abs(pred - p[TARGET].to_numpy(float))).groupby(p[by].to_numpy()).mean()


def compare(pred, ref, by="anion", column="pred", ref_column="pred"):
    """Per-group MAE of pred against ref: groups where pred is better, median difference, and the Wilcoxon
    signed-rank p over groups (the comparison used for our results, with by="anion")."""
    from scipy.stats import wilcoxon
    a, b = per_group_mae(pred, by, column), per_group_mae(ref, by, ref_column)
    d = a - b
    p = 1.0 if (d == 0).all() else float(wilcoxon(a, b).pvalue)
    return {"group": by, "n_groups": len(d), "better": int((d < 0).sum()), "median_diff": float(d.median()),
            "wilcoxon_p": p}


def kinds(cols):
    k = meta()["column_kind"]
    return {c: k[c] for c in cols}


def null_table(level, shuffle, seed):
    """The level's feature table with the columns in `shuffle` replaced by those of other ions or ILs: cation
    columns permuted together among the cations, anion columns among the anions, IL columns among the ILs (one
    permutation per kind, from seed). Each ion keeps a consistent but wrong identity, so a model can still tell
    the ions apart; if the real columns do no better than this, they only identify the ion. shuffle: a list of
    columns, or the name of a column group in feature_sets.json ("sigma", "wb97xd3", "lnKH", ...)."""
    if isinstance(shuffle, str):
        shuffle = meta()["groups"][shuffle]
    cols = columns(level)
    missing = [c for c in shuffle if c not in cols]
    if missing:
        raise ValueError(f"not in level {level}: {missing}")
    kind = kinds(shuffle)
    if "state" in kind.values():
        raise ValueError("state columns (T, P) cannot be shuffled")
    t = table()
    X = t[cols].copy()
    rng = np.random.default_rng(seed)
    for key in ("cation", "anion", "il"):
        sel = [c for c in shuffle if kind[c] == key]
        if not sel:
            continue
        grp = "IL" if key == "il" else key
        vals = t.groupby(grp)[sel].first()
        perm = pd.DataFrame(vals.to_numpy()[rng.permutation(len(vals))], index=vals.index, columns=sel)
        X[sel] = perm.loc[t[grp]].to_numpy()
    return X


def _cli():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("levels", help="list the feature levels")
    e = sub.add_parser("evaluate", help="score a predictions file")
    e.add_argument("file")
    e.add_argument("--split", default="leave_one_anion_out", choices=SPLITS)
    e.add_argument("--column", default="pred")
    e.add_argument("--against", help="reference predictions, file or file:column")
    r = sub.add_parser("reference", help="run the reference gradient boosting")
    r.add_argument("--level", default="phase5")
    r.add_argument("--split", default="leave_one_anion_out", choices=SPLITS)
    r.add_argument("--seed", type=int, default=42)
    r.add_argument("--out")
    n = sub.add_parser("null", help="reference model on shuffled-feature tables")
    n.add_argument("--level", default="phase5")
    n.add_argument("--shuffle", required=True)
    n.add_argument("--split", default="leave_one_anion_out", choices=SPLITS)
    n.add_argument("--draws", type=int, default=5)
    n.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    if a.cmd == "levels":
        for name, lv in meta()["levels"].items():
            print(f"{name:16s} {len(lv['columns']):3d} columns  {lv['description']}")
    elif a.cmd == "evaluate":
        res = evaluate(pd.read_csv(a.file), a.split, column=a.column)
        print(json.dumps(res, indent=1))
        if a.against:
            f, _, col = a.against.partition(":")
            print(json.dumps(compare(pd.read_csv(a.file), pd.read_csv(f), GROUP_OF[a.split], a.column, col or "pred"),
                             indent=1))
    elif a.cmd == "reference":
        pred = cross_val_predict(lambda: reference_model(a.seed), a.level, a.split)
        print(json.dumps(evaluate(pred, a.split), indent=1))
        if a.out:
            pd.DataFrame({"row": np.arange(len(pred)), "fold": _splits()[a.split], "pred": pred}).to_csv(
                a.out, index=False, float_format="%.6g")
    elif a.cmd == "null":
        real = evaluate(cross_val_predict(lambda: reference_model(a.seed), a.level, a.split), a.split)
        print(f"real {a.level}: MAE {real['MAE']:.5f}, mean per-{real['group']} {real['mean_group_MAE']:.5f}")
        for k in range(a.draws):
            X = null_table(a.level, a.shuffle, seed=1000 + k)
            res = evaluate(cross_val_predict(lambda: reference_model(a.seed), a.level, a.split, X=X), a.split)
            print(f"null draw {k} ({a.shuffle} shuffled): MAE {res['MAE']:.5f}, "
                  f"mean per-{res['group']} {res['mean_group_MAE']:.5f}")


if __name__ == "__main__":
    _cli()
