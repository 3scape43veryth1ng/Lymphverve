"""Read pinned CELLxGENE distributions with version checks and resumable downloads."""

import http.client
import json
import os
import re
import shutil
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import h5py

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "v14"))
sys.path.insert(0, str(ROOT / "v18"))
from import_human import col

from atlas import CATALOG, digest, index

TABULA = json.loads((ROOT / "v19/tabula.json").read_text(encoding="utf-8"))["tabula"]
STUDIES = ("tabula", "hca", "immune")


def inspection(path, key):
    """Never treat a catalog row count or an HTML page as an expression matrix."""
    spec = CATALOG[key]
    if not h5py.is_hdf5(path):
        raise ValueError("The response is not HDF5")
    with h5py.File(path, "r") as f:
        n = len(index(f["obs"]))
        if n != int(spec["total_cell_count"]):
            raise ValueError("Observation count differs from pinned release")
        raw = "raw/X" if "raw/X" in f else "X"
        matrix = f[raw]
        shape = tuple(
            int(i)
            for i in (
                matrix.shape
                if isinstance(matrix, h5py.Dataset)
                else matrix.attrs["shape"]
            )
        )
        if (
            len(shape) != 2
            or shape[0] != n
            or shape[1] != len(index(f["raw/var" if raw == "raw/X" else "var"]))
        ):
            raise ValueError("Inconsistent matrix shape")
        if "uns/dataset_id" in f:
            value = f["uns/dataset_id"][()]
            if isinstance(value, bytes):
                value = value.decode()
            if value != spec["dataset_id"]:
                raise ValueError("Wrong embedded dataset ID")
        flags = col(f["obs"], ["is_primary_data"], "unknown").str.strip().str.lower()
        primary = int(flags.isin(["true", "1"]).sum())
        if key == "tabula" and (
            spec["dataset_version_id"] != TABULA["dataset_version_id"]
            or path.stat().st_size != TABULA["assets"][0]["filesize"]
            or shape[1] != TABULA["feature_count"]
            or raw != "raw/X"
            or primary != 0
            or not flags.isin(["false", "0"]).all()
        ):
            raise ValueError(
                "Unexpected Tabula data version, primary flag, byte count or gene dimension"
            )
        return {
            "dataset_id": spec["dataset_id"],
            "dataset_version_id": spec["dataset_version_id"],
            "url": spec["h5ad_url"],
            "matrix": raw,
            "shape": list(shape),
            "size": path.stat().st_size,
            "primaryRows": primary,
            "otherRows": int(flags.isin(["false", "0"]).sum()),
        }


def write_json(path, record):
    tmp = path.with_suffix(path.suffix + ".pending")
    tmp.write_text(
        json.dumps(record, indent=2, ensure_ascii=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    os.replace(tmp, path)


class SecureRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if not newurl.lower().startswith("https://"):
            raise ValueError("Insecure redirect")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def transfer(url, path, expected=None, opener=None):
    """A partial file is reusable only with an HTTP entity validator and an exact Content-Range."""
    opener = opener or urllib.request.build_opener(SecureRedirect())
    side = path.with_suffix(".resume.json")
    metadata = json.loads(side.read_text()) if side.is_file() else {}
    offset = (
        path.stat().st_size
        if path.is_file() and metadata.get("url") == url and metadata.get("etag")
        else 0
    )
    if (
        offset
        and offset == metadata.get("bytes")
        and (expected is None or offset == expected)
    ):
        return
    headers = {
        "Accept-Encoding": "identity",
        "User-Agent": "Lymphverve/19 human LN study",
    }
    if offset:
        headers.update({"Range": f"bytes={offset}-", "If-Range": metadata["etag"]})
    req = urllib.request.Request(url, headers=headers)
    with opener.open(req, timeout=180) as res:
        if not res.geturl().lower().startswith("https://"):
            raise ValueError("Insecure response")
        etag = res.headers.get("ETag", "")
        if etag.startswith("W/"):
            etag = ""
        if res.status == 206:
            match = re.fullmatch(
                r"bytes (\d+)-(\d+)/(\d+)", res.headers.get("Content-Range", "")
            )
            if (
                not offset
                or not match
                or int(match[1]) != offset
                or int(match[2]) + 1 != int(match[3])
                or etag != metadata.get("etag")
            ):
                raise ValueError(
                    "Unexpected range response. Existing partial file preserved."
                )
            size = int(match[3])
            if metadata.get("bytes") and size != metadata["bytes"]:
                raise ValueError("Changing asset size")
        elif res.status == 200:
            offset = 0
            size = int(res.headers.get("Content-Length", 0)) or expected
        else:
            raise ValueError(f"Unexpected HTTP status {res.status}")
        if expected and size != expected:
            raise ValueError("Wrong asset size")
        if size and size - offset > shutil.disk_usage(path.parent).free:
            raise OSError("Insufficient free space for this release")
        if res.headers.get("Content-Encoding", "identity") != "identity":
            raise ValueError("Expected an uncompressed response")
        with path.open("ab" if offset else "wb") as out:
            write_json(side, {"url": url, "etag": etag, "bytes": size})
            tick = 0
            while block := res.read(4 << 20):
                out.write(block)
                if time.monotonic() - tick >= 10:
                    tick = time.monotonic()
                    print(
                        f"{out.tell() / 1e9:.2f} GB"
                        + (f" / {size / 1e9:.2f} GB" if size else ""),
                        flush=True,
                    )
    if size and size != path.stat().st_size:
        raise ConnectionError("Interrupted asset transfer")


def obtain(key, folder):
    if key not in STUDIES:
        raise ValueError("Unsupported baseline study")
    spec = CATALOG[key]
    url = spec["h5ad_url"]
    name = spec["dataset_version_id"] + ".h5ad"
    if url != "https://datasets.cellxgene.cziscience.com/" + name:
        raise ValueError("Unexpected release URL")
    folder.mkdir(parents=True, exist_ok=True)
    dest = folder / name
    meta = dest.with_suffix(".source.json")
    part = dest.with_suffix(".part")
    if dest.exists():
        proof = inspection(dest, key)
        if meta.is_file():
            previous = json.loads(meta.read_text())
            if previous.get("sha256") != digest(dest):
                raise ValueError("Cached H5AD changed since last verified import")
        return dest, proof
    print("Reading", url, flush=True)
    for attempt in range(4):
        try:
            transfer(
                url, part, TABULA["assets"][0]["filesize"] if key == "tabula" else None
            )
            break
        except (
            ConnectionError,
            TimeoutError,
            urllib.error.URLError,
            http.client.IncompleteRead,
        ) as exc:
            if (
                attempt == 3
                or getattr(exc, "code", None) in (400, 401, 403, 404, 410)
                or "403" in str(exc)
            ):
                raise
            retry = getattr(exc, "headers", None)
            delay = retry.get("Retry-After", "") if retry else ""
            time.sleep(int(delay) if delay.isdecimal() else 3 * 2**attempt)
    proof = inspection(part, key)
    os.replace(part, dest)
    return dest, proof
