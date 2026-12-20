"""Extract only primary human lymph node cells. Works locally on public or private H5AD files."""

import argparse
import hashlib
import json
import re
import urllib.request
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from common import HERE, RNA_PANEL, classify, profile_extent, role, write
from scipy.sparse import csr_matrix

COLLECTIONS = {
    "tabula": (
        "e5f58829-1a66-40b5-a624-9046778e74f5",
        "18eb630b-a754-4111-8cd4-c24ec80aa5ec",
    ),
    "immune": (
        "62ef75e4-cbea-454e-a0ce-998ec40223d3",
        "1b9d8702-5af8-4142-85ed-020eb06ec4f6",
    ),
}


def fetch(name, folder):
    """Resolve a public H5AD asset using the CZ CELLxGENE collection API."""
    folder.mkdir(parents=True, exist_ok=True)
    collection, target = COLLECTIONS[name]
    url = "https://api.cellxgene.cziscience.com/curation/v1/collections/" + collection
    with urllib.request.urlopen(url, timeout=90) as response:
        data = json.load(response)
    candidates = data["datasets"]
    chosen = [d for d in candidates if d.get("dataset_id") == target]
    if not chosen:
        chosen = [
            d
            for d in candidates
            if (name == "immune" and d.get("title", "").lower() == "global")
            or (
                name == "tabula"
                and re.search("lymph[ _-]node", d.get("title", ""), re.IGNORECASE)
            )
        ]
    if len(chosen) != 1:
        raise ValueError(
            "Collection changed. Select an LN or Global file from "
            + url
            + " and use --input."
        )
    row = chosen[0]
    assets = [a for a in row["assets"] if a.get("filetype", "").lower() == "h5ad"]
    if len(assets) != 1:
        raise ValueError("Expected one H5AD asset")
    asset = assets[0]
    location = asset["url"]
    if not location.startswith("https://"):
        raise ValueError("Expected an HTTPS data asset")
    path = folder / (name + "-" + row["dataset_id"] + ".h5ad")
    if path.exists():
        raise FileExistsError("File already exists. Use --input " + str(path))
    part = path.with_suffix(".part")
    print(
        "Downloading",
        row["dataset_id"],
        asset.get("filesize", "unknown"),
        "bytes",
        flush=True,
    )
    with (
        urllib.request.urlopen(location, timeout=180) as stream,
        part.open("wb") as out,
    ):
        while chunk := stream.read(4 << 20):
            out.write(chunk)
    if asset.get("filesize") and part.stat().st_size != int(asset["filesize"]):
        raise ValueError("Incomplete download")
    if not h5py.is_hdf5(part):
        raise ValueError("Expected an HDF5 file")
    part.rename(path)
    return path


def readarr(a):
    return a.asstr()[:] if a.dtype.kind in "SO" else a[:]


def column(group, name):
    v = group[name]
    if isinstance(v, h5py.Dataset):
        return readarr(v)
    if "categories" in v:
        codes = v["codes"][:]
        cats = readarr(v["categories"])
        return np.append(cats.astype(object), "")[codes]
    if "mask" in v:
        return np.where(v["mask"][:], "", readarr(v["values"]))
    raise ValueError("Unsupported column " + name)


def index(g):
    return column(g, g.attrs.get("_index", "_index"))


def col(obs, options, default=None):
    for key in options:
        if key in obs:
            return pd.Series(column(obs, key)).fillna("").astype(str)
    if default is None:
        raise ValueError("Missing metadata field " + str(options))
    return pd.Series([default] * len(index(obs)), dtype="str")


def select(obs, site=None, disease="normal", allow_secondary=False):
    def one(keys):
        # Some CELLxGENE schema versions place a single organism in uns.
        if any(k in obs for k in keys):
            return col(obs, keys).str.strip().str.lower()
        for k in keys:
            if "uns/" + k in obs.file:
                value = obs.file["uns/" + k][()]
                if isinstance(value, bytes):
                    value = value.decode()
                return pd.Series(str(value).lower(), index=np.arange(len(index(obs))))
        raise ValueError("Missing organism metadata")

    species = one(["organism", "organism_ontology_term_id"])
    is_human = species.isin(["homo sapiens", "ncbitaxon:9606", "human"])
    region = (
        col(obs, ["tissue", "tissue_ontology_term_id"])
        .str.lower()
        .replace(
            {
                "uberon:0000029": "lymph node",
                "uberon:0001542": "inguinal lymph node",
                "uberon:0002509": "mesenteric lymph node",
                "uberon:0007644": "thoracic lymph node",
                "uberon:0039167": "bronchopulmonary lymph node",
            }
        )
        .str.strip()
        .str.replace("_", " ")
    )
    broad = col(obs, ["tissue_general"], "").str.lower().str.replace("_", " ")
    # Do not accept a mixed tissue string, organ metastasis or default all organs.
    local = region.str.fullmatch(r"(?:[a-z\-]+ )*lymph nodes?") & ~region.str.contains(
        "metasta|tumor|cancer|blood|other |non-"
    )
    local &= ~region.str.contains("[,;/+]")
    local &= broad.isin(["", "lymph node", "lymph nodes", "unknown"]) | (
        broad == region
    )
    keep = is_human & local
    if "tissue_type" in obs:
        keep &= col(obs, ["tissue_type"]).str.lower().isin(["tissue", ""])
    if site:
        keep &= region.eq(site.lower().replace("_", " "))
    if disease != "all":
        health = col(obs, ["disease", "disease_ontology_term_id"]).str.lower()
        keep &= (
            health.isin(["normal", "healthy", "pato:0000461"])
            if disease == "normal"
            else health.eq(disease.lower())
        )
    if not allow_secondary:
        primary = col(obs, ["is_primary_data"]).str.lower()
        keep &= primary.isin(["true", "1"])
    if not keep.any():
        raise ValueError(
            "No eligible human LN cells. Inspect tissue, organism, disease and is_primary_data."
        )
    return keep.to_numpy(), region.to_numpy()


def matrix_slice(
    file, key, rows, genes, *, logged=False, full_totals=None, ambiguous=None
):
    """Stream CSR in contiguous blocks. No whole-atlas densification."""
    data = file[key]
    group = file["raw/var" if key == "raw/X" else "var"]
    symbols = col(
        group, ["feature_name", "gene_symbols", "gene_symbol"], ""
    ).values.astype(object)
    idx = index(group)
    symbols = [sym or name for sym, name in zip(symbols, idx, strict=True)]
    bridge = json.loads((HERE / "bridge.json").read_text())
    lookup = {a: b for a, b in zip(bridge["hid"], bridge["genes"], strict=True)}
    # Some raw/var tables supply Ensembl IDs only. Keep disambiguated
    # symbols tied to the reference ID rather than guessing from a prefix.
    panel = json.loads((HERE / "human-panel.json").read_text(encoding="utf-8"))[
        "symbols"
    ]
    lookup.update(panel)
    ids = [str(key).split(".")[0] for key in idx]
    names = [
        panel.get(gid, lookup.get(str(g).split(".")[0], str(g)))
        for gid, g in zip(ids, symbols, strict=True)
    ]
    # A GENCODE 48 matrix can contain P2RY8 on both X and Y. Neither
    # select one arbitrarily nor sum a possibly duplicated measurement.
    loci = [gid for gid, g in zip(ids, names, strict=True) if g == "P2RY8"]
    if len(loci) == 2 and set(loci) == {"ENSG00000182162", "ENSG00000292333"}:
        if ambiguous is not None:
            ambiguous["P2RY8"] = loci
        names = ["" if g == "P2RY8" else g for g in names]
    gene_col = {g: i for i, g in enumerate(names)}
    target = [g for g in genes if g in gene_col]
    if len(target) < 8:
        raise ValueError(
            "Fewer than 8 marker genes matched. Supply gene symbols in var.feature_name."
        )
    sel = [gene_col[g] for g in target]
    if len(set(sel)) != len(sel) or len(target) != sum(n in target for n in names):
        raise ValueError("Non-unique gene symbols in the selected panel")
    sparse = isinstance(data, h5py.Group)
    if sparse and data.attrs.get("encoding-type") != "csr_matrix":
        raise ValueError("Use CSR or dense H5AD. Convert CSC to CSR before import.")
    shape = tuple(data.attrs["shape"]) if sparse else data.shape
    if shape != (len(rows), len(names)):
        raise ValueError("Inconsistent expression dimensions")
    result = []
    for start in range(0, len(rows), 1024):
        m = rows[start : start + 1024]
        if not m.any():
            continue
        if sparse:
            ptr = data["indptr"][start : start + len(m) + 1]
            a, b = map(int, [ptr[0], ptr[-1]])
            block = csr_matrix(
                (data["data"][a:b], data["indices"][a:b], ptr - a),
                shape=(len(m), len(names)),
            )[m]
            block.eliminate_zeros()
            vals = block.data
            part = block[:, sel].toarray()
            total = np.asarray(block.sum(axis=1)).ravel()
            detected = block.getnnz(axis=1)
        else:
            vals = data[start : start + len(m)][m]
            part = vals[:, sel]
            total = vals.sum(1)
            detected = (vals > 0).sum(1)
        if not np.isfinite(vals).all() or (vals < 0).any():
            raise ValueError("Negative or nonfinite expression")
        if not logged:
            if np.any(np.abs(vals - np.rint(vals)) > 1e-4):
                raise ValueError(
                    "Input is not counts. Use --logged only for log1p CP10K."
                )
            if full_totals is not None:
                library = full_totals[start : start + len(m)][m]
                if (library < total).any():
                    raise ValueError("Panel counts exceed full library totals")
            else:
                library = total
            part = np.log1p(part * 10000.0 / np.maximum(1, library[:, None]))
        elif (vals > np.log1p(10000) + 0.001).any():
            raise ValueError("Values exceed log1p CP10K")
        result.append((part, total, detected))
    return target, *[np.concatenate(x) for x in zip(*result, strict=True)]


def project(x, symbols, types, states):
    coords = [None] * len(x)
    for kind in ["B", "CD4", "CD8"]:
        ix = np.flatnonzero(types == kind)
        if not len(ix):
            continue
        panel = (
            "MS4A1 IGHD TCL1A CD27 BCL6 RGS13 AICDA MKI67 CD38 IRF4 PRDM1 XBP1 JCHAIN CXCR5 CCR7"
            if kind == "B"
            else "TCF7 LEF1 CCR7 IL7R SELL S1PR1 CD27 GZMB PRF1 IFNG PDCD1 ICOS CXCR5 MKI67 CD69"
        ).split()
        columns = [symbols.index(k) for k in panel if k in symbols]
        roots = states[ix] == "Naive"
        if len(columns) < 5 or roots.sum() < 5:
            continue
        y = x[ix][:, columns]
        valid = (y > 0).sum(1) >= 2
        if np.count_nonzero(valid & roots) < 5:
            continue
        distances = profile_extent(y, roots, valid)
        for k, d in zip(ix, distances, strict=True):
            coords[k] = d
    return coords


def extract(
    path,
    out,
    matrix=None,
    logged=False,
    site=None,
    disease="normal",
    allow_secondary=False,
    census=None,
):
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        keep, regions = select(obs, site, disease, allow_secondary)
        key = matrix or ("raw/X" if "raw/X" in f and not logged else "X")
        genes, x, totals, detected = matrix_slice(
            f,
            key,
            keep,
            RNA_PANEL,
            logged=logged,
            full_totals=column(obs, "raw_sum") if census else None,
        )
        if census:
            # The matrix contains a marker panel only. Retain full-library denominators.
            totals = column(obs, "raw_sum")[keep].astype(float)
            detected = column(obs, "nnz")[keep].astype(int)
            if logged or not np.isfinite(totals).all() or (totals <= 0).any():
                raise ValueError("Require Census raw counts and positive raw_sum.")
        labels = col(obs, ["cell_type", "cell_ontology_class"]).values[keep]
        classes = np.array([classify(s) for s in labels])
        states = np.array([role(s) for s in labels])
        pt = project(x, genes, classes, states)
        codes, donors = pd.factorize(
            col(obs, ["donor_id", "donor"], "Unspecified").values[keep]
        )
        columns = {
            "type": labels,
            "donor": [
                "D" + str(i + 1)
                if donors[i] not in ("", "Unspecified", "unknown")
                else "Unknown"
                for i in codes
            ],
            "site": regions[keep],
            "method": col(obs, ["assay", "method"], "Unspecified").values[keep],
        }
        categories = {k: sorted(set(z)) for k, z in columns.items()}
        encoded = [pd.Categorical(z, categories[k]).codes for k, z in columns.items()]
        roster = (
            np.stack(
                [
                    *encoded,
                    np.rint(totals) if not logged else np.full(len(x), -1),
                    detected,
                    np.full(len(x), -1),
                ],
                axis=1,
            )
            .astype(int)
            .tolist()
        )
        fmt = {
            "format": "Lymphverve-human-1",
            "categories": categories,
            "types": [classify(t) for t in categories["type"]],
            "states": [role(t) for t in categories["type"]],
            "rows": roster,
            "pt": pt,
            "genes": genes,
            "expression": np.round(x, 4).tolist(),
            "collection": "Local human LN · " + disease,
            "total": len(keep),
            "matrix": key,
            "units": "log1p CP10K",
            "includeSecondary": allow_secondary,
            "source": path.name
            if path.name.startswith(("tabula-", "immune-"))
            else "local",
            "site": site,
        }
        if census:
            dataset = col(obs, ["dataset_id"]).values[keep]
            refs = sorted(set(dataset))
            fmt["datasets"] = refs
            fmt["study"] = pd.Categorical(dataset, categories=refs).codes.tolist()
            fmt["collection"] = "CZ CELLxGENE Census " + census
            fmt["source"] = "Census panel"
    with path.open("rb") as src:
        fmt["sha256"] = hashlib.file_digest(src, "sha256").hexdigest()
    write(out, fmt)
    print(
        "Retained",
        len(x),
        "of",
        len(keep),
        "observations,",
        len(genes),
        "genes,",
        len(donors),
        "donor labels,",
        sum(v is not None for v in pt),
        "rooted coordinates",
    )
    return fmt


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--input", type=Path)
    group.add_argument("--collection", choices=COLLECTIONS)
    cli.add_argument("--out", type=Path, default=Path("private/human/ln.json"))
    cli.add_argument("--site")
    cli.add_argument("--disease", default="normal")
    cli.add_argument("--include-secondary", action="store_true")
    cli.add_argument("--matrix", choices=["raw/X", "X"])
    cli.add_argument(
        "--logged", action="store_true", help="Use only with existing log1p CP10K"
    )
    args = cli.parse_args()
    if args.out.exists():
        raise SystemExit("Output exists. Select a new --out path.")
    path = args.input or fetch(args.collection, args.out.parent)
    extract(
        path,
        args.out,
        args.matrix,
        args.logged,
        args.site,
        args.disease,
        args.include_secondary,
    )
