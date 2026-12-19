"""Audit all three detectors independently and retain the reasons a candidate was dropped."""

from local import *
from collections import Counter
from statistics import mean


def components(points, adjacency, keep):
    visited = set()
    pieces = []
    for k in np.flatnonzero(keep):
        if k in visited:
            continue
        path = [k]
        visited.add(k)
        for a in path:
            for b in adjacency[a]:
                if b not in visited and keep[b]:
                    visited.add(b)
                    path.append(b)
        if len(path) >= 14:
            pieces.append(points[path])
    return sorted(pieces, key=len, reverse=True)


def describe(pts, xy, B, F, cut):
    c = pts.mean(axis=0)
    offsets = pts - c
    r = math.sqrt(sorted(np.sum(offsets**2, axis=1))[math.ceil(len(pts) * 0.8) - 1])
    mat = offsets.T @ offsets
    shape = 27 * np.linalg.det(mat) / np.trace(mat) ** 3
    R = max(32, r)
    d = np.sum((xy - c) ** 2, axis=1)
    interior = B[d <= R * R]
    rim = B[(d > (R + 12) ** 2) & (d <= (R + 44) ** 2)]
    i = interior.mean() if len(interior) > 0 else 0
    o = rim.mean() if len(rim) > 0 else 0
    f = int(np.sum(np.sum((F - c) ** 2, axis=1) <= R**2))
    tests = [
        ("size", 18 <= r <= 88),
        ("shape", shape >= 0.1),
        ("cells", min(len(interior), len(rim)) >= 100),
        ("coreShare", i >= cut / 100),
        ("contrast", i - o >= 0.12),
    ]
    reasons = [k for k, ok in tests if not ok]
    return dict(
        n=len(pts),
        x=c[0],
        y=c[1],
        z=c[2],
        r80=r,
        shape=shape,
        R=R,
        nInner=len(interior),
        nRim=len(rim),
        inner=i,
        rim=o,
        contrast=i - o,
        FDC=f,
        candidate=int(not reasons),
        failed=" ".join(reasons),
    )


def analyze(file, points, tissue, adjacency):
    label = file.stem
    data = load(label)
    mask = {
        (r["t"], r["cut"]): r
        for r in json.loads(file.with_suffix(".mask").read_text())
        if r["view"] == "tissue"
    }
    current = read_gz(file.with_suffix(".json.gz"))
    assert np.array_equal(np.array(current["points"]), points)
    rows = []
    status = []
    for k, (s, counts) in enumerate(zip(data["series"], current["map"])):
        t = s["t"]
        frame_data = frame(label, t)
        cells = np.array(frame_data["rows"])
        xyz = cells[:, 1:4] * 0.36
        p = cells[:, 0] < 2
        f = xyz[cells[:, 0] == 4][np.array(frame_data["net"])[:, 0] >= 0.5]
        b, c = np.array(counts).T
        for z, cut in enumerate((65, 70, 75)):
            keep = (b >= 50) & (100 * b >= cut * (b + c))
            for view, ok, source in [
                ("all", keep, s["info"][z]),
                ("tissue", keep & tissue, mask[t, cut]),
            ]:
                chunks = components(points, adjacency, ok)
                found = [describe(pts, xyz[p], cells[p, 0], f, cut) for pts in chunks]
                candidates = [v for v in found if v["candidate"]]
                assert (
                    len(found) == source["count"]
                    and len(candidates) == source["candidate"]
                ), (label, t, view)
                joint = [v for v in candidates if v["FDC"] > 0]
                giant = int(
                    ok.sum() >= 28 and bool(found) and found[0]["n"] / ok.sum() >= 0.8
                )
                assert giant == source["giant"]
                pairs = 0
                for j, a in enumerate(joint):
                    for e in joint[j + 1 :]:
                        if (
                            not giant
                            and sum((a[l] - e[l]) ** 2 for l in "xyz")
                            >= (a["R"] + e["R"]) ** 2
                        ):
                            pairs += 1
                assert pairs == source["pairs"]
                stop = (
                    "paired"
                    if pairs
                    else "tooFewRegions"
                    if len(found) < 2
                    else "candidateFilter"
                    if len(candidates) < 2
                    else "noFDCpair"
                    if len(joint) < 2
                    else "giant"
                    if giant
                    else "overlap"
                )
                meta = dict(id=label, t=t, view=view, cut=cut)
                status.append(
                    dict(
                        **meta,
                        regions=len(found),
                        candidates=len(candidates),
                        withFDC=len(joint),
                        giant=giant,
                        pairs=pairs,
                        stage=stop,
                        minutes=source.get("minutes"),
                        segregation_pp=s["within20_pp"],
                    )
                )
                rows.extend(dict(**meta, rank=j + 1, **a) for j, a in enumerate(found))
    return rows, status


if __name__ == "__main__":
    data = np.loadtxt(out / "probes.csv", delimiter=",", skiprows=1)
    points = data[:, 1:4]
    allowed = data[:, 6].astype(bool)
    adjacency = cKDTree(points).query_ball_tree(cKDTree(points), r=18)
    rows = []
    status = []
    tails = []
    for f in sorted(cache.glob("*.done")):
        if not f.with_suffix(".mask").exists():
            continue
        fn = f.with_suffix(".stages")
        if not fn.exists() or fn.stat().st_mtime < max(
            a.stat().st_mtime for a in (f, f.with_suffix(".mask"), Path(__file__))
        ):
            fn.write_text(
                json.dumps(analyze(f, points, allowed, adjacency), default=float)
            )
        detail, states = json.loads(fn.read_text())
        rows.extend(detail)
        status.extend(states)
        for view in ["all", "tissue"]:
            seq = [
                s
                for s in states
                if s["view"] == view
                and s["cut"] == 70
                and 240 <= s["t"] <= 360
                and s["t"] % 10 == 0
            ]
            assert len(seq) == 13
            hist = Counter(e["stage"] for e in seq)
            lost = [s["t"] for s in seq if not s["pairs"]]
            starts = [s["t"] for s in seq if s["pairs"] and s["minutes"] == 0]
            tails.append(
                dict(
                    id=f.stem,
                    view=view,
                    **{
                        key: hist[key]
                        for key in (
                            "paired",
                            "tooFewRegions",
                            "candidateFilter",
                            "noFDCpair",
                            "giant",
                            "overlap",
                        )
                    },
                    lastNoPair=max(lost, default=None),
                    starts=" ".join(map(str, starts)),
                    meanSeg_pp=mean(q["segregation_pp"] for q in seq),
                )
            )
        print(f.stem, len(detail), flush=True)
    save("stages", status)
    save("regions", rows)
    save("late-stages", tails)
