"""Export compressed network coordinates in reference µm and FDC state at each snapshot."""

from local import *

dest = Path("study/assets")


def convert(id):
    target = dest / (id + ".net.gz")
    if target.exists() and target.stat().st_mtime > max(
        f.stat().st_mtime for f in (raw / id).glob("*.gz")
    ):
        return
    d = load(id)
    edges = [[i, j] for i, j, _ in d["meta"]["links"]]
    nodes = []
    for e in d["series"]:
        fr = frame(id, e["t"])
        pts = [
            [x * 0.36, y * 0.36, z * 0.36] for v, x, y, z, *_ in fr["rows"] if v == 4
        ]
        assert len(pts) == len(fr["net"])
        # Store exact doubles for the 32 µm neighbourhood query.
        nodes.append([[*pt, net[0]] for pt, net in zip(pts, fr["net"])])
    target.write_bytes(
        gzip.compress(
            json.dumps(
                {"edges": edges, "nodes": nodes}, separators=(",", ":")
            ).encode(),
            compresslevel=4,
            mtime=0,
        )
    )


if __name__ == "__main__":
    dest.mkdir(exist_ok=True)
    for f in sorted(cache.glob("*.done")):
        convert(f.stem)
