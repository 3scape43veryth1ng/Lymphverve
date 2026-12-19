"""Read normal primary human LN RNA from a pinned official Census release on a connected computer."""

import argparse
import re
from pathlib import Path
from tempfile import TemporaryDirectory

from common import RNA_PANEL
from import_human import extract

SPECIES = "Homo sapiens"
RELEASE = "2025-11-08"
FILTER = (
    "is_primary_data == True and disease == 'normal' and tissue_general == 'lymph node'"
)
FIELDS = [
    "soma_joinid",
    "tissue_general",
    "tissue",
    "tissue_type",
    "is_primary_data",
    "disease",
    "dataset_id",
    "donor_id",
    "assay",
    "cell_type",
    "raw_sum",
    "nnz",
]


def download(client, root, release, out, datasets=(), list_only=False):
    query = FILTER
    if datasets:
        if not all(re.fullmatch(r"[a-f0-9-]{36}", k) for k in datasets):
            raise ValueError("Use dataset UUIDs.")
        query += " and dataset_id in " + repr(list(datasets))
    obs = client.get_obs(root, SPECIES, value_filter=query, column_names=FIELDS)
    if obs.empty:
        raise ValueError("No primary normal lymph node observations in this selection.")
    print(obs.groupby(["dataset_id", "tissue"], observed=True).size().to_string())
    if list_only:
        return
    if out.exists():
        raise FileExistsError("Use a new --out path.")
    if len(obs) > 300000:
        raise ValueError(
            "Select a subset with --dataset. The browser supports up to 300,000 cells."
        )
    if not obs.soma_joinid.is_unique:
        raise ValueError("Duplicate observation IDs")
    metadata = (
        root["census_info"]["datasets"]
        .read(column_names=["dataset_id", "soma_joinid"])
        .concat()
        .to_pandas()
    )
    ids = (
        metadata.set_index("dataset_id")
        .loc[sorted(set(obs.dataset_id)), "soma_joinid"]
        .values
    )
    var = client.get_var(root, SPECIES, column_names=["soma_joinid", "feature_name"])
    var = var[var.feature_name.isin(RNA_PANEL)]
    var = var[~var.feature_name.duplicated(keep=False)]
    present = client.get_presence_matrix(root, SPECIES, "RNA")[ids, :][
        :, var.soma_joinid.values
    ].toarray()
    eligible = var.soma_joinid.values[present.astype(bool).all(0)]
    if len(eligible) < 8:
        raise ValueError("Too few common panel genes. Choose one dataset.")
    a = client.get_anndata(
        root,
        organism=SPECIES,
        X_name="raw",
        obs_coords=obs.soma_joinid.values,
        var_coords=eligible,
        obs_column_names=FIELDS,
        var_column_names=["feature_name", "soma_joinid"],
    )
    if not a.obs.soma_joinid.is_unique or set(a.obs.soma_joinid) != set(
        obs.soma_joinid
    ):
        raise ValueError("Census changed between metadata and expression reads")
    a.obs["organism"] = SPECIES
    donor = a.obs.donor_id.astype("string").fillna("unknown").astype(str)
    a.obs["donor_id"] = (a.obs.dataset_id.astype(str) + "/" + donor).where(
        ~donor.str.lower().isin(["", "unknown", "na"]), "unknown"
    )
    with TemporaryDirectory() as folder:
        temp = Path(folder) / "panel.h5ad"
        if hasattr(a.X, "tocsr"):
            a.X = a.X.tocsr()
        a.write_h5ad(temp)
        return extract(temp, out, matrix="X", census=release)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--release", default=RELEASE)
    cli.add_argument("--dataset", action="append", default=[])
    cli.add_argument("--list", action="store_true")
    cli.add_argument("--out", type=Path, default=Path("private/human/census.json"))
    args = cli.parse_args()
    import cellxgene_census as client

    with client.open_soma(census_version=args.release) as root:
        download(client, root, args.release, args.out, args.dataset, args.list)
