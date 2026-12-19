"""Compact, lossless browser layers. Probe counts are stored as little-endian uint16."""

from local import *
from base64 import b64encode

assets = Path("study/assets")
assets.mkdir(exist_ok=True)


def brief(row):
    return [
        row[k] for k in ["count", "candidate", "pairs", "minutes", "giant", "share"]
    ]


def audits():
    def rows(name):
        with (out / (name + ".csv")).open(encoding="utf-8-sig") as h:
            yield from csv.DictReader(h)

    def key(e):
        return e["id"], int(e["t"]), e["view"], int(e["cut"])

    checks = {key(r): [r["stage"], []] for r in rows("stages")}
    for q in rows("regions"):
        checks[key(q)][1].append(
            [
                int(q["n"]),
                round(float(q["inner"]), 6),
                round(float(q["contrast"]), 6),
                int(q["FDC"]),
                q["failed"],
            ]
        )
    return checks


def run():
    checks = audits()
    summary = []
    coordinates = None
    for file in sorted(cache.glob("*.done")):
        id = file.stem
        if not (cache / f"{id}.mask").exists():
            continue
        mask = json.loads((cache / f"{id}.mask").read_text())
        mask = {(q["t"], q["cut"]): q for q in mask if q["view"] == "tissue"}
        d = load(id)
        tag = {
            k: d["meta"][k]
            for k in (
                "id",
                "mode",
                "F",
                "P",
                "M",
                "condition",
                "duration",
                "cfg",
                "initial",
            )
        }
        series = []
        for s in d["series"]:
            t = s["t"]
            m = mask[t, 70]
            series.append(
                dict(
                    t=t,
                    audit=[
                        [checks[id, t, w, c] for c in [65, 70, 75]]
                        for w in ("all", "tissue")
                    ],
                    b=s["B"],
                    tCells=s["T"],
                    fdc=s["fdc"],
                    N=s["N"],
                    original=[
                        brief({**z, "minutes": z.get("minutes")}) for z in s["info"]
                    ],
                    tissue=[brief(mask[t, c]) for c in [65, 70, 75]],
                    saddle=[s["bridge"].get("frac"), m["saddle"]],
                    flow=s["flow_um_s"],
                    cx=s["cx"],
                    c19=s["c19"],
                    bound=s["bound"],
                    disp=s["displacement_um"],
                )
            )
        tag["series"] = series
        summary.append(tag)
        mp = read_gz(cache / (id + ".json.gz"))
        if not coordinates:
            coordinates = mp["points"]
        assert coordinates == mp["points"] and len(series) == len(mp["map"])
        a = np.asarray(mp["map"])
        assert (
            a.shape == (len(series), len(coordinates), 2)
            and 0 <= a.min() <= a.max() < 65536
        )
        file = assets / (id + ".bin.gz")
        file.write_bytes(
            gzip.compress(a.astype("<u2").tobytes(), compresslevel=6, mtime=0)
        )
    package = {"xyz": coordinates, "runs": summary}
    (assets / "study.json.gz").write_bytes(
        gzip.compress(
            json.dumps(package, separators=(",", ":"), allow_nan=False).encode(),
            mtime=0,
        )
    )
    print(len(summary), "trials,", len(coordinates), "probes")


if __name__ == "__main__":
    run()
