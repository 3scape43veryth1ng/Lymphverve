"""Build a Windows x64 study ZIP from a Git revision, its human viewer and locked runtimes."""

import argparse
import hashlib
import json
import subprocess
import tempfile
import zipfile
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = "Lymphverve/"


def runtime_members(filename, archive):
    for info in archive.infolist():
        if info.is_dir():
            continue
        name = info.filename
        if PurePosixPath(name).is_absolute() or ".." in name.split("/") or "\\" in name:
            raise ValueError("Invalid archive path")
        if filename == "python.zip":
            if not name.startswith("tools/"):
                continue
            rel = name.removeprefix("tools/")
            if rel.startswith(
                ("libs/", "include/", "Lib/site-packages/", "Lib/ensurepip/")
            ):
                continue
            dst = "python/" + rel
        elif filename == "node.zip":
            rel = name.partition("/")[2]
            if rel not in {"node.exe", "LICENSE", "README.md"}:
                continue
            dst = "node/" + rel
        else:
            # These wheels install directly under site-packages and have no .data sections.
            if ".data/" in name:
                raise ValueError("Wheel layout changed")
            if name.endswith(".whl"):
                continue
            dst = "python/Lib/site-packages/" + name
        yield ARCHIVE + "runtime/" + dst, info


def build(path, cache):
    hashes = json.loads((ROOT / "v19/windows-lock.json").read_text(encoding="utf-8"))
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as temp:
        repo = Path(temp) / "source.zip"
        out = Path(temp) / "windows.zip"
        subprocess.run(
            [
                "git",
                "archive",
                "--format=zip",
                "--prefix=" + ARCHIVE,
                "-o",
                str(repo),
                "HEAD",
            ],
            check=True,
            cwd=ROOT,
        )
        with zipfile.ZipFile(
            out, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=4
        ) as z:
            with zipfile.ZipFile(repo) as src:
                for info in src.infolist():
                    if info.is_dir():
                        continue
                    content = src.read(info)
                    if info.filename.endswith(".cmd"):
                        content = content.replace(b"\r\n", b"\n").replace(
                            b"\n", b"\r\n"
                        )
                    z.writestr(info.filename, content)
            viewer = "Lymphverve-Human.html"
            z.write(ROOT / viewer, ARCHIVE + viewer)
            for name, expected in hashes.items():
                file = cache / ("win" if name.endswith(".zip") else "wheels") / name
                with file.open("rb") as f:
                    if hashlib.file_digest(f, "sha256").hexdigest() != expected:
                        raise ValueError("Download checksum mismatch for " + name)
                with zipfile.ZipFile(file) as vendor:
                    for dest, info in runtime_members(name, vendor):
                        z.writestr(dest, vendor.read(info))
        with zipfile.ZipFile(out) as result:
            paths = result.namelist()
            if result.testzip() or len(paths) != len({p.lower() for p in paths}):
                raise ValueError("Duplicate or corrupt bundle members")
            if any(
                p.endswith((".h5ad", ".part", ".env", "/ucrtbase.dll"))
                or p.startswith(ARCHIVE + "private/")
                for p in paths
            ):
                raise ValueError("Unexpected file in portable archive")
            for member in (
                "Run-D.cmd",
                "v19/study.py",
                "runtime/python/python.exe",
                "runtime/node/node.exe",
                "runtime/python/LICENSE.txt",
                "runtime/node/LICENSE",
            ):
                result.getinfo(ARCHIVE + member)
        out.replace(path)
    with path.open("rb") as f:
        print(hashlib.file_digest(f, "sha256").hexdigest(), path.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cache", type=Path, default=ROOT / ".cache/v19")
    args = parser.parse_args()
    build(args.output.resolve(), args.cache)
