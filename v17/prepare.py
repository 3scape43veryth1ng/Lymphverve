"""Prepare blood summary statistics and new stromal fields. Only derived values are persisted."""

import hashlib
import json
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
CACHE = BASE / ".cache/v17"
NH = "2d6fd5228166f0c2842146d348b9e2825f31974a"
FILES = {
    "cbc": (
        "laboratory/complete_blood_count.csv",
        "9e3bdd02634535f86ce332dee2911241ac1d6876d19f5d77615abcdfc87c567d",
    ),
    "demo": (
        "demographics/demographics.csv",
        "cb3df5358e390fd1abfbd0356df0ffd2c80252a7fe10dbef357e75c587149257",
    ),
}


def survey(k):
    name, digest = FILES[k]
    file = CACHE / (k + ".csv")
    if not file.exists():
        CACHE.mkdir(exist_ok=True, parents=True)
        repo = CACHE / "NHANES_Data"
        if not repo.exists():
            subprocess.run(
                [
                    "git",
                    "clone",
                    "--no-checkout",
                    "https://github.com/oconnoag/NHANES_Data.git",
                    str(repo),
                ],
                check=True,
            )
        file.write_bytes(
            subprocess.check_output(
                ["git", "show", NH + ":2015-2016_nhanes_raw/" + name], cwd=repo
            )
        )
    assert hashlib.sha256(file.read_bytes()).hexdigest() == digest
    return pd.read_csv(file)


def blood():
    d = survey("cbc").merge(survey("demo"), on="SEQN", validate="one_to_one")
    a = d[d.RIDAGEYR.between(20, 60) & d.LBDLYMNO.notna()]
    assert (a.LBDLYMNO - a.LBXWBCSI * a.LBXLYPCT / 100).abs().max() < 0.051
    assert len(a) == 3569
    data = {"count": len(a)}
    for p in [5, 25, 50, 75, 95]:
        data["p" + str(p)] = round(a.LBDLYMNO.quantile(p / 100) * 1000)
    return data


def prepare():
    section = json.loads((BASE / "v14/atlas.json").read_text())["section"]
    matrix = ad.read_h5ad(BASE / "private/v15/Visium-4035-counts.h5ad")
    manifest = json.loads((BASE / "v15/sources.json").read_text())
    assert matrix.uns["source_sha256"] == manifest["visium.h5"]["sha256"]
    assert matrix.shape == (4035, 36601)
    v = matrix[section["barcodes"]].copy()
    assert v.obs.matched.all()
    lib = np.asarray(v.X.sum(axis=1)).ravel()
    n = len(lib)
    assert n == 3991 and min(lib) > 0
    i, j = np.array(section["edges"]).T
    a, b = np.r_[i, j], np.r_[j, i]
    detection = {}
    panels = {}

    def panel(key, genes):
        panels[key] = genes.split()
        fields = []
        for gene in genes.split():
            idx = np.flatnonzero(v.var.gene_symbol.values == gene)
            assert idx.size, gene
            u = np.asarray(v.X[:, idx].sum(axis=1)).ravel()
            detection[gene] = int(np.count_nonzero(u))
            y = np.log1p(u * 1e4 / lib)
            y = (y + 0.5 * np.bincount(a, y[b], minlength=n)) / (
                1 + 0.5 * np.bincount(a, minlength=n)
            )
            if y.max():
                fields.append(np.minimum(y / (np.quantile(y, 0.98) or y.max()), 1))
        mean = np.mean(fields, axis=0)
        return np.minimum(mean / np.quantile(mean, 0.98), 1)

    x = {
        "fdc": panel("fdc", "CXCL13 CR1 CR2 MFGE8 FDCSP VCAM1"),
        "trc": panel("trc", "CCL19 CCL21 IL7 PDPN"),
        "mrc": panel("mrc", "TNFSF11 MADCAM1 ENPP2"),
        "crc": panel("crc", "CXCL12 CXCL14 DCN"),
        "pv": panel("pv", "CD34 PI16 COL15A1 PDGFRA"),
        "lt": panel("lt", "LTBR TNFRSF1A TNFRSF1B"),
        "adhesion": panel("adhesion", "ICAM1 VCAM1 CD34 CHST4"),
        "gcSignal": panel("gcSignal", "S1PR2 GNA13 ARHGEF1"),
        "help": panel("help", "ICOS CD40LG IL21"),
        "clearance": panel("clearance", "SGPL1 PLPP3"),
    }
    # Test-only comparisons on the actual section. These labels are never exported to the engine.
    abundance = np.array(section["abundance"])
    fdc = abundance[:, section["types"].index("FDC")]
    tfh = abundance[:, section["types"].index("T_CD4+_TfH_GC")]
    diagnostic = {
        "FDC_abundance_rho": spearmanr(fdc, x["fdc"]).statistic,
        "Tfh_GC_abundance_rho": spearmanr(tfh, x["help"]).statistic,
    }
    manual = BASE / ".cache/v14/gc.csv"
    if manual.exists():
        sources = json.loads((BASE / "v14/sources.json").read_text())
        assert (
            hashlib.sha256(manual.read_bytes()).hexdigest()
            == sources["gc.csv"]["sha256"]
        )
        target = (
            pd.read_csv(manual, index_col=0)
            .loc[list(section["barcodes"]), "GC"]
            .eq("GC")
            .values
        )
        m = int(target.sum())
        diagnostic["positive_spots"] = m
        diagnostic["auc"] = {
            name: float((rankdata(y)[target].sum() - m * (m + 1) / 2) / (m * (n - m)))
            for name, y in x.items()
        }
    # Count original templates rather than the number of agents reusing each one.
    ref = json.loads((BASE / "private/v15/payload.json").read_text())["cells"]
    assay = ref["observed"]
    assert len(ref["rows"]) == 225
    diagnostic["templates"] = {}
    for state in ("all", "GC", "Tfh"):
        ids = [
            j
            for j, row in enumerate(ref["rows"])
            if state == "all" or ref["states"][row[0]] == state
        ]
        support = {"n": len(ids)}
        for gene in (
            "LTB",
            "TNF",
            "S1PR2",
            "GNA13",
            "ARHGEF1",
            "P2RY8",
            "CD40LG",
            "IL21",
        ):
            col = assay["symbols"].index(gene)
            support[gene] = sum(
                col in assay["index"][assay["ptr"][j] : assay["ptr"][j + 1]]
                for j in ids
            )
        diagnostic["templates"][state] = support
    out = {
        "blood": blood(),
        "panels": panels,
        "detection": detection,
        "fields": {key: y.round(5).tolist() for key, y in x.items()},
    }
    (HERE / "fields.json").write_text(
        json.dumps(out, separators=(",", ":"), allow_nan=False) + "\n"
    )
    print(out["blood"], detection, diagnostic)
    (CACHE / "spatial-check.json").write_text(
        json.dumps(diagnostic, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    prepare()
