"""Offline parser tests with synthetic CSVs only. Run from project root."""

import csv
import io
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tempfile

from organ.afk import META, acquire, reduce_scores

meta = "kinase_accession,kinase_name,kinase_group,kinase_family\nID1,A,G,F\nID2,B,G,F\n"


def convert(d):
    f = io.StringIO()
    w = csv.writer(f)
    w.writerow(["resource_id"])
    w.writerow([1, "", "DEMO", "", "", 123, "T", json.dumps(d), 0.0, "test"])
    f.seek(0)
    return reduce_scores(io.StringIO(meta), f, 1, expected=(2, 1))


a = convert({"ID1": 0.1, "ID2": 0.4})
assert a["sites"] == [["DEMO", "T123", "test", [[1, 0.4]]]] and a["top1"] == [0, 1]
for data in [{"ID1": 1}, {"ID1": 0, "OTHER": 1}, {"ID1": float("nan"), "ID2": 0.4}]:
    try:
        convert(data)
    except ValueError:
        continue
    raise AssertionError("bad score set accepted")
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)
    (path / META).write_text(meta)
    try:
        acquire(path, False)
    except ValueError:
        pass
    else:
        raise AssertionError("checksum guard failed")
print("Synthetic AFK parsing, accession coverage, finite scores and hash rejection OK")
