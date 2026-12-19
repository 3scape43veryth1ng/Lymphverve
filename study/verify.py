"""Consistency checks for the data release and material-balance tests."""

from local import *
from design import sets
from collections import Counter


def readcsv(name):
    with (out / (name + ".csv")).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def verify(partial=False):
    designs = {"-".join(map(str, v[:-1])): v for l in sets.values() for v in l}
    recipe = readcsv("identity")
    names = {e["id"] for e in recipe}
    if not partial:
        assert names == set(designs), (names - set(designs), set(designs) - names)
    total = sum(
        1 + designs[k][-1] // 10 + (36 if designs[k][-1] == 420 else 0) for k in names
    )
    assert len(readcsv("trajectory")) == total * 3
    assert len(readcsv("dual-endpoints")) == len(names) * 6
    assert len(readcsv("tissue-mask")) == (total + 158) * 3
    assert len(readcsv("minute-320-360")) == 82
    assert len(readcsv("grid-sensitivity")) == 2 * 43 * 2 * 8
    assert len(readcsv("local")) == len(names) * 30
    assert len(readcsv("stages")) == 6 * total
    assert len(readcsv("late-stages")) == len(names) * 2
    assert len(readcsv("null")) == len(names) * 2
    if not partial:
        assert len(readcsv("map-agreement")) == 66 * 37
        assert len(readcsv("alignment")) >= 8
        assert len(readcsv("dual-conditions")) == 12 * 6
        ext = readcsv("extension")
        assert len(ext) == (211 + 43) * 6
        origin = {
            (int(r["t"]), r["view"], int(r["cut"])): r
            for r in readcsv("stages")
            if r["id"] == "fixed-302-302-301-base"
        }
        for r in ext:
            if int(r["t"]) > 360 or r["step_min"] != "10":
                continue
            prev = origin[int(r["t"]), r["view"], int(r["cut"])]
            assert all(
                float(prev[x]) == float(r[x]) for x in ("minutes", "pairs", "giant")
            )
    results = readcsv("dual-endpoints")
    for e in results:
        d = designs[e["id"]]
        assert int(e["stable"]) == (int(e["minutes"]) >= 120)
        if e["cut"] == "70" and d[0] == "native" and d[1] == d[3]:
            target = {"all": {301: 210, 302: 10}, "tissue": {301: 210, 302: 180}}
            assert int(e["minutes"]) == target[e["view"]][d[1]]
        if d[-2] == "staticFlow":
            assert float(e["flow_um_s"]) == 0
        if d[-2] == "locked":
            assert float(e["frc_um"]) == 0 and float(e["volume"]) == 1
    nameset = set()
    package = read_gz(Path("study/assets/study.json.gz"))
    for entry in package["runs"]:
        id = entry["id"]
        nameset.add(id)
        meta = load(id)["meta"]
        n = len(entry["series"])
        assert (
            len(gzip.decompress((Path("study/assets") / (id + ".bin.gz")).read_bytes()))
            == n * 1795 * 4
        )
        data = read_gz(Path("study/assets") / (id + ".net.gz"))
        assert len(data["nodes"]) == n
        assert all(len(v) == entry["initial"]["nFRC"] for v in data["nodes"])
        for snap in entry["series"]:
            for j, view in enumerate(("original", "tissue")):
                for k, v in enumerate(snap[view]):
                    reason, groups = snap["audit"][j][k]
                    assert (
                        len(groups) == v[0] and sum(not g[-1] for g in groups) == v[1]
                    )
                    assert (reason == "paired") == (v[2] > 0)
        e = next(r for r in entry["series"] if r["t"] == 360)
        for a in [q for q in results if q["id"] == id]:
            k = (int(a["cut"]) - 65) // 5
            b = e["original" if a["view"] == "all" else "tissue"][k]
            assert int(a["minutes"]) == b[3] and int(a["pairs"]) == b[2]
        if entry["condition"].startswith("rewire"):
            original = load("fixed-%d-301-301-base" % entry["F"])["meta"]
            a, b = [m["links"] for m in (original, meta)]
            assert Counter(j for t in a for j in t[:2]) == Counter(
                j for t in b for j in t[:2]
            )
            assert a[:122] == b[:122]
            assert (
                len(set(tuple(t[:2]) for t in a) - set(tuple(t[:2]) for t in b)) == 48
            )
    assert nameset == names
    print(
        "Verified",
        len(names),
        "trajectories,",
        total,
        "snapshots,",
        len(results),
        "endpoints.",
    )


if __name__ == "__main__":
    verify()
