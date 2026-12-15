"""Step 5.2 baseline: Chemprop (directed message passing neural network) on the cation and anion graphs,
leave-one-anion-out, the same 23 folds as our gradient boosting.

Model: Chemprop v2 multicomponent MPNN, one message-passing block per ion (cation, anion; not shared),
mean aggregation, the two ion vectors concatenated with the state/extra descriptors, then a feed-forward
regressor on x(CO2). Every fold: early stopping on the validation MSE of whole training ILs held out
(common.val_split), best epoch restored, then the held-out anion predicted.

Extra descriptors (--extra), standardised on the training rows of each fold:
  tp      T and ln P only: the graphs must carry all of the chemistry      -> chemprop_tp
  phys    the Phase 5 set (wB97X-D3 + counts + ln K_H + sigma-moments, with T, P) -> chemprop_phys
          ("graph + physics": does a graph add anything to our 42 features?)

--foundation chemeleon starts both message-passing blocks from CheMeleon (Burns et al. 2025, a Chemprop
model pretrained on Mordred descriptors of 1M PubChem molecules), the pretrained-representation baseline.
The weights (chemeleon_mp.pt, about 35 MB) are downloaded from Zenodo once, into this folder.

Output: results/chemprop_<extra>[_chemeleon]__seed<k>.csv (row, anion, y, pred) and a .json with the
settings and best epochs.

Run (GPU picked up automatically; about 1-3 min per fold on a recent GPU):
    python run_chemprop.py --smoke                    # 2 anions, 3 epochs: check the install
    python run_chemprop.py --extra tp
    python run_chemprop.py --extra phys
    python run_chemprop.py --extra tp --foundation chemeleon
"""
import copy
import os
import shutil
import time
import warnings

import numpy as np

from common import HERE, folds, load, parser, save, val_split, done

CHEMELEON_URL = "https://zenodo.org/records/15460715/files/chemeleon_mp.pt"


def extra_columns(sets, extra):
    if extra == "tp":
        return ["Temperature_K", "lnP"]
    return [c if c != "Pressure_kPa" else "lnP" for c in sets["phase5"]]


def message_passing(foundation, nn, torch):
    if foundation == "none":
        return nn.BondMessagePassing()
    path = os.path.join(HERE, "chemeleon_mp.pt")
    if not os.path.exists(path):  # download to a temporary name, so a stalled download leaves no bad file
        import socket
        from urllib.request import urlretrieve
        print(f"downloading {CHEMELEON_URL}", flush=True)
        socket.setdefaulttimeout(60)
        urlretrieve(CHEMELEON_URL, path + ".part")
        os.replace(path + ".part", path)
    ckpt = torch.load(path, weights_only=True)
    mp = nn.BondMessagePassing(**ckpt["hyper_parameters"])
    mp.load_state_dict(ckpt["state_dict"])
    return mp


def main():
    p = parser(__doc__.splitlines()[0])
    p.add_argument("--extra", choices=["tp", "phys"], default="tp")
    p.add_argument("--foundation", choices=["none", "chemeleon"], default="none")
    p.add_argument("--epochs", type=int, default=100)
    p.add_argument("--patience", type=int, default=15)
    p.add_argument("--batch", type=int, default=64)
    p.add_argument("--workers", type=int, default=0, help="dataloader workers")
    a = p.parse_args()

    import torch
    from lightning import pytorch as pl
    from lightning.pytorch.callbacks import EarlyStopping, ModelCheckpoint
    from chemprop import data, featurizers, models, nn
    from sklearn.preprocessing import StandardScaler
    warnings.filterwarnings("ignore", ".*does not have many workers.*")
    torch.set_float32_matmul_precision("high")

    df, sets = load()
    df["lnP"] = np.log(df.Pressure_kPa)
    cols = extra_columns(sets, a.extra)
    name = f"chemprop_{a.extra}" + ("_chemeleon" if a.foundation != "none" else "")
    if a.smoke:
        a.only, a.epochs, a.seeds, name = ["[BF4]", "[MeSO3]"], 3, a.seeds[:1], name + "_smoke"
    featurizer = featurizers.SimpleMoleculeMolGraphFeaturizer()
    graphs = {s: data.MoleculeDatapoint.from_smi(s).mol for s in set(df.cation_smiles) | set(df.anion_smiles)}
    base_mp = message_passing(a.foundation, nn, torch)
    y = df.y.to_numpy(float)
    print(f"{name}: {len(df)} rows, extra descriptors {len(cols)}, device "
          f"{'cuda' if torch.cuda.is_available() else 'cpu'}", flush=True)

    def dataset(idx, xd):
        # targets and X_d ride on component 0 (collate_multicomponent takes them from there)
        cat = [data.MoleculeDatapoint(mol=graphs[df.cation_smiles.iat[i]], y=y[i:i + 1], x_d=xd[k])
               for k, i in enumerate(idx)]
        an = [data.MoleculeDatapoint(mol=graphs[df.anion_smiles.iat[i]]) for i in idx]
        return data.MulticomponentDataset([data.MoleculeDataset(cat, featurizer),
                                           data.MoleculeDataset(an, featurizer)])

    for seed in a.seeds:
        if done(name, seed) and not (a.redo or a.smoke):
            print(f"{name} seed {seed}: already done, skipped", flush=True)
            continue
        t0, oof, info = time.time(), np.full(len(df), np.nan), {"columns": cols, "folds": {}}
        for anion, tr, te in folds(df, a.only):
            pl.seed_everything(seed, workers=True)
            fit, val = val_split(df, tr, seed)
            sx = StandardScaler().fit(df[cols].iloc[fit].to_numpy(float))
            xd = {k: sx.transform(df[cols].iloc[idx].to_numpy(float)).astype(np.float32)
                  for k, idx in (("fit", fit), ("val", val), ("te", te))}
            d_fit, d_val, d_te = dataset(fit, xd["fit"]), dataset(val, xd["val"]), dataset(te, xd["te"])

            mcmp = nn.MulticomponentMessagePassing(blocks=[copy.deepcopy(base_mp) for _ in range(2)],
                                                   n_components=2, shared=False)
            # x(CO2) is already in [0, 1] (sd about 0.2), so targets are not rescaled: training, val_loss
            # and predictions are then all on the same scale, whatever Chemprop does with output_transform
            ffn = nn.RegressionFFN(input_dim=mcmp.output_dim + len(cols))
            model = models.MulticomponentMPNN(mcmp, nn.MeanAggregation(), ffn, batch_norm=False,
                                              metrics=[nn.metrics.MAE()])
            ckdir = os.path.join(HERE, "results", "ckpt", f"{name}__seed{seed}")
            shutil.rmtree(ckdir, ignore_errors=True)  # never pick up a checkpoint of an earlier run
            ckpt = ModelCheckpoint(monitor="val_loss", mode="min", save_top_k=1, dirpath=ckdir)
            trainer = pl.Trainer(max_epochs=a.epochs, accelerator="auto", devices=1, logger=False,
                                 enable_progress_bar=False, enable_model_summary=False, deterministic=False,
                                 callbacks=[ckpt, EarlyStopping("val_loss", patience=a.patience, mode="min")])
            kw = dict(num_workers=a.workers)
            trainer.fit(model, data.build_dataloader(d_fit, batch_size=a.batch, seed=seed, **kw),
                        data.build_dataloader(d_val, batch_size=256, shuffle=False, **kw))
            pred = trainer.predict(dataloaders=data.build_dataloader(d_te, batch_size=256, shuffle=False, **kw),
                                   ckpt_path="best", weights_only=False)  # our own checkpoint, just written
            oof[te] = torch.cat(pred).cpu().numpy().ravel()
            best = int(os.path.basename(ckpt.best_model_path).split("epoch=")[1].split("-")[0])
            shutil.rmtree(ckdir, ignore_errors=True)
            err = np.abs(oof[te] - y[te]).mean()
            info["folds"][anion] = dict(best_epoch=best, mae=float(err), n_fit=len(fit), n_val=len(val))
            print(f"  seed {seed} {anion:10s} MAE {err:.4f}  best epoch {best:3d}  "
                  f"[{time.time() - t0:5.0f} s]", flush=True)
        info.update(vars(a))
        save(name, seed, df, oof, info, t0)


if __name__ == "__main__":
    main()
