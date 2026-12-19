"""Additional Rodda subtype means. Reuse the same checksum-verified file as v3."""

from pathlib import Path
import sys, hashlib, json, rdata

root = Path(__file__).resolve().parent
raw = Path(sys.argv[1]) / "rodda.rda"
ref = json.loads((root.parent / "follicle/atlas.json").read_text())
assert hashlib.sha256(raw.read_bytes()).hexdigest() == ref["files"]["rodda.rda"][1]
x = rdata.read_rda(raw)["ref_lymphnodestromal"]
genes = [
    "Il7",
    "Tnfsf13b",
    "Ch25h",
    "Cyp7b1",
    "Hsd3b7",
    "Vegfa",
    "Vegfc",
    "Icam1",
    "Vcam1",
    "Pdpn",
    "Ltbr",
    "Ifngr1",
]
assert x.shape == (16773, 9)
(root / "markers.json").write_text(
    json.dumps(x.loc[genes].round(6).T.to_dict("index"), indent=2, allow_nan=False)
)
