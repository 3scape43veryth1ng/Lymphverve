"""Keep the whole-capsule primary readout and the post hoc tissue-only readout separate."""

from local import *
from report import contrasts, fields
from statistics import mean
from itertools import combinations


def summarize(id):
    r = load(id)
    d = r["series"]
    q = fields(r["meta"])
    status = [t for t in d if t["t"] % 10 == 0 and t["t"] <= 360]
    assert len(status) == 37
    masks = json.loads((cache / (id + ".mask")).read_text())
    mask = {(e["t"], e["cut"]): e for e in masks if e["view"] == "tissue"}
    out = []
    for j, cut in enumerate([65, 70, 75]):
        for v in ("all", "tissue"):
            s = (
                [
                    {**x["info"][j], "saddle": x["bridge"].get("frac"), "t": x["t"]}
                    for x in status
                ]
                if v == "all"
                else [mask[x["t"], cut] for x in status]
            )
            assert not s[0]["count"] and not s[0]["pairs"]
            end = s[-1]
            e = status[-1]
            last = s[24:]
            br = [x["saddle"] for x in last if x["saddle"] is not None]
            out.append(
                {
                    **q,
                    "cut": cut,
                    "view": v,
                    "firstPair": next((x["t"] for x in s if x["pairs"]), None),
                    "firstStable": next((x["t"] for x in s if x["stable"]), None),
                    "minutes": end["minutes"],
                    "peak": max(z["minutes"] for z in s),
                    "stable": end["stable"],
                    "count": end["count"],
                    "candidates": end["candidate"],
                    "pairs": end["pairs"],
                    "nPairs4to6h": sum(x["pairs"] > 0 for x in last),
                    "giant4to6h": sum(x["giant"] for x in last),
                    "nJoins": sum(x["joins"] for x in s),
                    "saddle4to6h": mean(br) if br else None,
                    "bridgeSamples": len(br),
                    "saddle6h": end["saddle"],
                    "FDC": e["fdc"],
                    "FDCsoft": e["fdcSum"],
                    "Bshare": e["B"] / (e["B"] + e["T"]),
                    "B": e["B"],
                    "T": e["T"],
                    "within20_pp": e["within20_pp"],
                    "flow_um_s": e["flow_um_s"],
                    "frc_um": e["displacement_um"],
                    "volume": e["volume"],
                    "B_area": end["area"],
                }
            )
    return out


def process():
    runs = [
        f.stem for f in sorted(cache.glob("*.done")) if f.with_suffix(".mask").exists()
    ]
    allrows = sum([summarize(id) for id in runs], [])
    rows = [r for r in allrows if r["cut"] == 70]
    save("dual-endpoints", allrows)
    terms = []
    pairs = []
    changes = []
    for v in ["all", "tissue"]:
        terms.extend(
            dict(view=v, **t) for t in contrasts([r for r in allrows if r["view"] == v])
        )
        for cut in [65, 70, 75]:
            q = [
                e
                for e in allrows
                if e["mode"] == "fixed" and e["cut"] == cut and e["view"] == v
            ]
            for a, b in combinations(q, 2):
                f = [k for k in ("F", "P", "M", "condition") if a[k] != b[k]]
                if len(f) != 1:
                    continue
                k = f[0]
                if k != "condition" and a["condition"] == b["condition"] == "base":
                    start, end = sorted([a, b], key=lambda d: d[k])
                    if k == "M" and end[k] > 302:
                        continue
                    pairs.append(
                        dict(
                            view=v,
                            cut=cut,
                            factor=k,
                            low=start["id"],
                            high=end["id"],
                            minutes301=start["minutes"],
                            minutes302=end["minutes"],
                            difference=end["minutes"] - start["minutes"],
                            changed=int(end["stable"] != start["stable"]),
                        )
                    )
                if k == "condition" and "base" in [a[k], b[k]]:
                    start, end = sorted([a, b], key=lambda d: d[k] != "base")
                    changes.append(
                        dict(
                            view=v,
                            cut=cut,
                            F=end["F"],
                            condition=end["condition"],
                            reference=start["minutes"],
                            measured=end["minutes"],
                            delta=end["minutes"] - start["minutes"],
                            referenceStable=start["stable"],
                            stable=end["stable"],
                            FDC=end["FDC"],
                            within20_pp=end["within20_pp"],
                        )
                    )
    if terms:
        save("dual-contrasts", terms)
    if pairs:
        save("pairs", pairs)
    if changes:
        save("dual-conditions", changes)
    for r in rows:
        if r["view"] == "all":
            continue
        other = next(a for a in rows if a["view"] == "all" and a["id"] == r["id"])
        print(
            r["id"],
            f"{other['minutes']:3} → {r['minutes']:3}",
            "pair",
            r["firstPair"],
            "peak",
            r["peak"],
            "FDC",
            r["FDC"],
            "seg",
            round(r["within20_pp"], 1),
            "saddle",
            round(r["saddle4to6h"] or 0, 3),
        )
    for item in terms:
        if item["cut"] == 70 and item["metric"] == "minutes":
            print(item)


if __name__ == "__main__":
    process()
