"""Fit sparse whole-transcriptome models and screen ligand complexes without densifying X."""

import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.linalg import solve


def normalized(a):
    counts = sparse.csr_matrix(a.X, dtype=np.float64)
    if (
        np.any(counts.data < 0)
        or not np.isfinite(counts.data).all()
        or not a.var_names.str.upper().is_unique
    ):
        raise ValueError("Require non-negative finite counts and unique gene symbols")
    sums = np.asarray(counts.sum(axis=1)).ravel()
    if "total" in a.obs:
        total = a.obs.total.to_numpy(float)
        if not np.isfinite(total).all() or (total < sums).any():
            raise ValueError("Invalid library size")
        sums = total
    if (sums <= 0).any():
        raise ValueError("Empty library")
    return counts.multiply((1e4 / sums)[:, None]).tocsr()


def reference(a, key):
    cp = normalized(a)
    out = {}
    for k in sorted(set(a.obs[key].astype(str))):
        m = a.obs[key].astype(str).values == k
        x = np.asarray(cp[m].mean(axis=0)).ravel()
        out[k] = {
            g: round(float(v), 7) for g, v in zip(a.var_names.str.upper(), x) if v > 0
        }
    return out


def screen(db, ref, out):
    import rdata

    cc = rdata.read_rda(db)["CellChatDB.mouse"]
    complexes = {
        k: [str(g) for g in v if pd.notna(g) and g] for k, v in cc["complex"].iterrows()
    }
    rows = []
    for _, r in cc["interaction"].iterrows():

        def genes(key, r=r):
            return complexes.get(r[key], [r[key]])

        def detected(part):
            return [
                t
                for t, values in ref.items()
                if all(values.get(g.upper(), 0) > 0 for g in part)
            ]

        lig, rec = genes("ligand"), genes("receptor")
        sender, receiver = detected(lig), detected(rec)
        rows.append(
            {
                "id": r.interaction_name,
                "pathway": r.pathway_name,
                "mode": r.annotation,
                "ligand": "+".join(lig),
                "receptor": "+".join(rec),
                "source": ",".join(sender),
                "target": ",".join(receiver),
                "evidence": r.evidence,
                "agonist": r.agonist,
                "antagonist": r.antagonist,
                "coactivator": r.co_A_receptor,
                "coinhibitor": r.co_I_receptor,
                "status": "review" if sender and receiver else "insufficient-detection",
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(out, index=False)
    return {
        "sha256": hashlib.sha256(db.read_bytes()).hexdigest(),
        "rows": len(df),
        "candidate": int((df.status == "review").sum()),
        "unique_ids": int(df.id.nunique()),
        "included_by_default": 0,
    }


def example_features(a):
    """RNA proxy inputs. Do not include these genes in the target matrix."""
    groups = {
        "ERK": ["Mapk1", "Mapk3", "Dusp6"],
        "AKT": ["Akt1", "Akt2", "Pik3cd"],
        "NFkB": ["Nfkb1", "Rela", "Nfkbia"],
        "proximal": ["Lck", "Syk", "Zap70"],
        "CCR7": ["Ccr7"],
        "CXCR5": ["Cxcr5"],
        "STAT1": ["Stat1", "Irf1"],
    }
    genes = a.var_names.str.upper()
    used = set()
    cp = normalized(a)
    frame = {}
    for k, members in groups.items():
        sel = genes.isin([g.upper() for g in members])
        if not sel.any():
            continue
        used.update(a.var_names[sel])
        vals = np.asarray(cp[:, sel].mean(axis=1)).ravel()
        frame[k] = vals / (1 + vals)
    return pd.DataFrame(frame, index=a.obs_names), used


def train(
    a, output, holdout, split="batch", key="cell_type", pair=None, dt=None, alpha=10.0
):
    """Multi-output ridge, a held-out group and one residual RMSE per gene."""
    y = normalized(a)
    y.data = np.log1p(y.data)
    batch = a.obs[split].astype(str).to_numpy()
    kinds = a.obs[key].astype(str).to_numpy()
    types = sorted(set(kinds))
    if pair:
        if not dt or dt <= 0 or not np.isfinite(dt):
            raise ValueError("Positive --seconds required")
        # The caller supplies measured, temporally paired states, one per future RNA observation.
        cov = pd.read_csv(pair, index_col=0)
        if not cov.index.is_unique or not a.obs_names.isin(cov.index).all():
            raise ValueError("Missing or duplicate row IDs")
        cov = cov.loc[a.obs_names]
        used = set()
    else:
        cov, used = example_features(a)
        dt = 0
    if not np.isfinite(cov.to_numpy(float)).all():
        raise ValueError("Invalid state")
    names = ["type." + k for k in types] + list(cov.columns)
    x = np.column_stack(
        [(kinds == k).astype(float) for k in types] + [cov.to_numpy(float)]
    )
    test = batch == holdout
    if not test.any() or test.all() or not set(kinds[test]).issubset(kinds[~test]):
        raise ValueError("Invalid held-out group or unseen type")
    target = ~a.var_names.isin(used)
    y = y[:, target].tocsr()
    if not y.shape[1]:
        raise ValueError("No independent targets")
    x0 = x[~test].mean(axis=0)
    x -= x0
    train = x[~test]
    intercept = np.asarray(y[~test].mean(axis=0)).ravel()
    weights = solve(
        train.T @ train + alpha * np.eye(x.shape[1]),
        (y[~test].T @ train).T,
        assume_a="pos",
    )
    rss = np.zeros(y.shape[1])
    naive = np.zeros_like(rss)
    by_type = {
        t: np.asarray(y[(kinds == t) & ~test].mean(axis=0)).ravel() for t in types
    }
    for indices in np.array_split(np.flatnonzero(test), max(1, test.sum() // 96)):
        observed = y[indices].toarray()
        pred = np.maximum(0, intercept + x[indices] @ weights)
        rss += np.sum((observed - pred) ** 2, axis=0)
        naive += np.sum(
            (observed - np.stack([by_type[kinds[i]] for i in indices])) ** 2, axis=0
        )
    error = np.sqrt(rss / test.sum())
    summary = {
        "mode": "paired" if pair else "cross-sectional",
        "seconds": dt,
        "split": split,
        "holdout": holdout,
        "train": int((~test).sum()),
        "test": int(test.sum()),
        "types": types,
        "features": names,
        "targets": y.shape[1],
        "rmse": float(np.sqrt(np.mean(error**2))),
        "type_only_rmse": float(np.sqrt(np.mean(naive / test.sum()))),
        "excluded_inputs": sorted(used),
        "alpha": alpha,
    }
    with h5py.File(output.with_suffix(".h5"), "w") as h:
        h.attrs["model"] = json.dumps(summary)
        for k, val in {
            "weights": weights,
            "intercept": intercept,
            "center": x0,
            "rmse": error,
            "genes": a.var_names[target].to_numpy(dtype="S"),
        }.items():
            h.create_dataset(k, data=val, compression="gzip")
    valid = np.flatnonzero(y[~test].getnnz(axis=0) > 0)

    def compact(v):
        return v.round(6).tolist()

    targets = a.var_names[target]
    result = {
        **summary,
        "center": compact(x0),
        "rows": [
            [
                targets[i],
                round(intercept[i], 6),
                round(error[i], 6),
                *compact(weights[:, i]),
            ]
            for i in valid
        ],
    }
    output.with_suffix(".json").write_text(
        json.dumps(result, separators=(",", ":"), allow_nan=False)
    )
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("directory", type=Path)
    p.add_argument("--label", default="cell_type")
    p.add_argument("--split", default="batch")
    p.add_argument("--holdout")
    p.add_argument("--pair", type=Path)
    p.add_argument("--seconds", type=int)
    p.add_argument("--cellchat", type=Path)
    p.add_argument("--rodda", type=Path)
    p.add_argument("--types", nargs="+")
    args = p.parse_args()
    folder = args.directory
    folder.mkdir(parents=True, exist_ok=True)
    a = ad.read_h5ad(args.input)
    if args.types:
        a = a[a.obs[args.label].isin(args.types)].copy()
    ref = reference(a, args.label)
    summary = {"cells": a.n_obs, "genes": a.n_vars}
    (folder / "prior.json").write_text(json.dumps({"ref": ref}, separators=(",", ":")))
    if args.rodda:
        rod = pd.read_csv(args.rodda, index_col=0)
        for t, v in rod.items():
            ref[t] = {k.upper(): float(y) for k, y in v.items() if y > 0}
    if args.cellchat:
        summary["CellChatDB.mouse"] = screen(args.cellchat, ref, folder / "screen.csv")
    if args.pair and not args.holdout:
        raise ValueError("Paired prediction requires held-out animals")
    if args.holdout:
        summary["fit"] = train(
            a,
            folder / "model",
            args.holdout,
            args.split,
            args.label,
            args.pair,
            args.seconds,
        )
    (folder / "summary.json").write_text(json.dumps(summary, indent=2))
    print(summary)


if __name__ == "__main__":
    main()
