from pathlib import Path
import json, csv, sys, subprocess
from statistics import mean

root = Path(__file__).resolve().parent
out = root / "results"
out.mkdir(exist_ok=True)
src = Path(sys.argv[1])
partial = "--partial" in sys.argv


def dump(name, rows):
    if not rows:
        return
    with (out / (name + ".csv")).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def load(name):
    with (out / (name + ".csv")).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


design = json.loads(
    subprocess.check_output(
        [
            "node",
            "--input-type=module",
            "-e",
            'import {arms} from "./naive/design.js"; console.log(JSON.stringify(arms))',
        ],
        cwd=root.parent,
    )
)
seeds = [42, 43, 44, 101, 102, 103]
events = []
regions = []
records = []
points = []
table = []
pairs = []
gaps = []
summary = {}
state = {}
snapshots = []
centres = []
segments = []
for key, (name, options, end) in design.items():
    v = []
    for seed in seeds:
        path = src / f"{key}-{seed}.json"
        if partial and not path.exists():
            continue
        r = json.loads(path.read_text())
        h = r["rows"]
        assert r["arm"] == key and r["seed"] == seed
        assert [t["minute"] for t in h] == list(range(0, 601, 10))
        assert all(r["cfg"][k] == u for k, u in options.items())
        assert all(
            t["entered"] == t["left"]
            and t["nT"] + t["nB"] + t["nFRC"] + t["nDC"] == r["geometry"]["cellCount"]
            for t in h
        )
        assert len(r["pairs"]) == h[-1]["bonds"]
        assert len({c[2] for c in r["cells"]}) == len(r["cells"])
        assert r["geometry"]["flowError"] < 1e-6
        for t in h:
            if t["minute"] <= 240 or not r["cfg"]["pulse"]:
                assert not any(
                    t[k]
                    for k in "antigen loadedDC presentingB activeT activeB tfh effT gcB plasma paired bonds bEver tEver".split()
                )
            if not r["cfg"]["dc"]:
                assert t["tEver"] == t["bonds"] == 0
            if not r["cfg"]["bcr"]:
                assert t["bEver"] == t["bonds"] == 0
            if not r["cfg"]["recognition"]:
                assert t["bonds"] == 0
            if not r["cfg"]["cd40"]:
                assert t["Bhelp"] == 0
        arm = key.removeprefix("m_")
        if arm in ("rest", "pulse", "noDC", "noBCR", "noPair", "noCD40", "rare"):
            token = ("m" if key.startswith("m_") else "x", seed)
            if token in state:
                assert state[token] == (r["baseline"], h[:25])
            else:
                state[token] = (r["baseline"], h[:25])
        z = dict(arm=key, seed=seed)
        records.extend({**z, **t} for t in h)
        events.extend({**z, **t} for t in r["pairs"])
        regions.extend({**z, **t} for t in r["centers"])
        gaps.append({**z, **r["geometry"]})
        row = {
            **z,
            **dict(
                early=h[24]["persistent"],
                earlyFDC=h[24]["withFDC"],
                earlyStrict=h[24]["strict"],
                earlyInternal=h[24]["internal"],
                earlyB=h[24]["Bexcess"],
                earlyNull=r["atStart"]["nullPositive"],
                anyBefore=int(any(t["persistent"] for t in h[:25])),
                anyEver=int(any(t["persistent"] for t in h)),
                lateNull=r["atEnd"]["nullPositive"],
                density=r["geometry"]["density"],
            ),
            **h[-1],
        }
        table.append(row)
        v.append(row)
        if seed == 42 and key in ["m_pulse", "m_rest"]:
            for fr in r["field"]:
                if not fr["cells"]:
                    continue
                for c in fr["cells"]:
                    snapshots.append(
                        dict(
                            **z,
                            minute=fr["minute"],
                            **dict(
                                zip(
                                    "uid type pos act pMHC Bcl6 Prdm1 firstAct firstBranch state entry contact help ICOS CD40 IL21 signal".split(),
                                    c,
                                )
                            ),
                        )
                    )
        if arm in ("rest", "pulse") and key.startswith("m_"):
            for m, cs in [(240, r["baseline"]), (600, r["cells"])]:
                for c in cs:
                    points.append(
                        [key, seed, m, *c[:2], *[round(x, 3) for x in r["sites"][c[2]]]]
                    )
            for i, line in enumerate(r["nodes"]):
                id = int(line[0])
                centres.append([key, seed, i, *r["sites"][id], *line[1:]])
            for edge in r["edges"]:
                segments.append([key, seed, *edge])
    if not v:
        continue
    avg = {k: mean(float(u[k]) for u in v) for k in v[0] if k not in ("arm", "seed")}
    for k in [
        "early",
        "earlyStrict",
        "persistent",
        "strict",
        "loose",
        "earlyFDC",
        "withFDC",
        "earlyInternal",
        "internal",
        "anyBefore",
        "anyEver",
        "bonds",
        "tfh",
        "effT",
        "gcB",
        "plasma",
    ]:
        avg[k + "N"] = sum(row[k] > 0 for row in v)
    summary[key] = {"n": len(v), **avg}
    print(
        key,
        len(v),
        *[
            round(avg[k], 2)
            for k in [
                "earlyN",
                "persistentN",
                "earlyFDCN",
                "earlyStrictN",
                "strictN",
                "anyEverN",
                "earlyB",
                "Bexcess",
                "activeT",
                "activeB",
                "bonds",
                "tfh",
                "effT",
                "gcB",
                "plasma",
            ]
        ],
    )
if not partial or "--preview" in sys.argv:
    if not partial:
        assert len(table) == 168
    dump("end", table)
    dump("geometry", gaps)
    dump("series", records)
    dump("conjugates", events)
    dump("regions", regions)
    dump("activation_42", snapshots)
    dump("summary", [{"arm": key, **row} for key, row in summary.items()])
    for fn, header, data in [
        ("positions", "arm seed minute uid type x y z", points),
        ("stroma", "arm seed node x y z FDC LT MRC hi lo Ag", centres),
        ("network", "arm seed a b conduit", segments),
    ]:
        with (out / (fn + ".csv")).open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.writer(f)
            w.writerow(header.split())
            w.writerows(data)
    curves = {}
    for k in ["m_rest", "m_pulse", "m_noCX", "m_noLT", "m_rare", "rest", "pulse"]:
        if k not in summary:
            continue
        curves[k] = [
            {
                b: round(
                    mean(x[b] for x in records if x["arm"] == k and x["minute"] == m), 4
                )
                for b in [
                    "minute",
                    "persistent",
                    "Bexcess",
                    "activeT",
                    "activeB",
                    "bonds",
                    "tfh",
                    "gcB",
                    "effT",
                    "plasma",
                ]
            }
            for m in range(0, 601, 10)
        ]
    web = dict(
        summary=summary,
        curves=curves,
        domains=load("domains"),
        mesh=load("mesh"),
        geometry=gaps[:6],
    )
    (out / "web.json").write_text(json.dumps(web, separators=(",", ":")))
