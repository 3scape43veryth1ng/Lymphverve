"""Conditional B/T relabeling. The null addresses a single-frame density map, never maintenance."""

from local import *
from scipy.sparse import csr_matrix


def component_sizes(use, adj):
    left = set(np.flatnonzero(use))
    sizes = []
    while left:
        stack = [left.pop()]
        for i in stack:
            for j in adj[i]:
                if j in left:
                    stack.append(j)
                    left.remove(j)
        if len(stack) >= 14:
            sizes.append(len(stack))
    return sorted(sizes, reverse=True)


def evaluate(id, points, tissue, adj, draws=199):
    meta = load(id)
    cells = np.array(frame(id, 360)["rows"])
    cells = cells[cells[:, 0] < 2]
    t = meta["series"]
    endpoint = next(k for k, r in enumerate(t) if r["t"] == 360)
    d = t[endpoint]
    coords = cells[:, 1:4] * 0.36
    n = len(cells)
    labels = cells[:, 0].astype(np.int32)
    # The same permutations are used across compatible cell counts.
    gen = np.random.default_rng(701018)
    cases = np.column_stack([labels] + [gen.permutation(labels) for _ in range(draws)])
    members = cKDTree(coords).query_ball_point(points, r=32)
    raw_counts = np.array([len(q) for q in members])
    col = np.concatenate(members).astype(int)
    rows = np.repeat(np.arange(len(points)), raw_counts)
    incidence = csr_matrix(
        (np.ones(len(rows), dtype=np.int32), (rows, col)), shape=(len(points), n)
    )
    b = incidence @ cases
    counts = read_gz(cache / (id + ".json.gz"))["map"][endpoint]
    assert np.array_equal(b[:, 0], np.asarray(counts)[:, 0])
    # Use integer arithmetic for B/(B+T)>=7/10.
    use = (b >= 50) & (10 * b >= 7 * raw_counts[:, None])
    out = []
    mask = json.loads((cache / (id + ".mask")).read_text())
    for name, valid in [("all", np.ones(len(points), bool)), ("tissue", tissue)]:
        sizes = [component_sizes(q & valid, adj) for q in use.T]
        expected = (
            d["info"][1]["count"]
            if name == "all"
            else next(
                a["count"]
                for a in mask
                if a["cut"] == 70 and a["t"] == 360 and a["view"] == "tissue"
            )
        )
        assert len(sizes[0]) == expected
        hits = sum(len(v) >= 2 for v in sizes[1:])
        out.append(
            dict(
                id=id,
                view=name,
                minute=360,
                cut=70,
                draws=draws,
                nB=labels.sum(),
                nT=n - labels.sum(),
                observedRegions=len(sizes[0]),
                observedSizes=" ".join(map(str, sizes[0])),
                nullWithOneOrMore=sum(len(v) >= 1 for v in sizes[1:]),
                nullWithTwoOrMore=hits,
                maxNullRegions=max(map(len, sizes[1:])),
                seed=701018,
            )
        )
    return out


if __name__ == "__main__":
    data = np.loadtxt(out / "probes.csv", delimiter=",", skiprows=1)
    points = data[:, 1:4]
    mask = data[:, 6].astype(bool)
    adj = cKDTree(points).query_ball_tree(cKDTree(points), r=18)
    rr = []
    for f in sorted(cache.glob("*.done")):
        if not f.with_suffix(".mask").exists():
            continue
        fn = f.with_suffix(".null")
        if not fn.exists() or fn.stat().st_mtime < max(
            v.stat().st_mtime for v in (f, f.with_suffix(".mask"), Path(__file__))
        ):
            fn.write_text(json.dumps(evaluate(f.stem, points, mask, adj), default=int))
        rr += json.loads(fn.read_text())
    save("null", rr)
    print(
        "Relabeled trials",
        len(rr) // 2,
        "largest number of regions in null maps",
        max(v["maxNullRegions"] for v in rr),
    )
