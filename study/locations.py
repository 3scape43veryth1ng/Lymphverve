"""At the same material coordinates, compare cell counts and FRC states."""

from local import *


def locations(f):
    meta = load(f)["meta"]
    ii, jj = np.array(meta["links"])[:, :2].astype(int).T
    ans = []
    for t in [0, 60, 120, 180, 240, 300, 330, 340, 350, 360]:
        r = frame(f, t)
        cells = np.array(r["rows"])
        net = np.array(r["net"])
        xyz = cells[:, 1:4] * 0.36
        for loc in [[48, 0, 36], [36, 0, 36], [36, 0, 48]]:
            d = np.linalg.norm(xyz - loc, axis=-1)
            close = d <= 32
            which = close[cells[:, 0] == 4]
            fdc = net[:, 0] >= 0.5
            B = (close & (cells[:, 0] == 1)).sum()
            T = (close & (cells[:, 0] == 0)).sum()
            als = xyz[cells[:, 0] == 4]

            def meanWithin(k):
                if which.sum() == 0:
                    return None
                return net[which, k].mean()

            x, y, z = loc
            a, b = als[ii], als[jj]
            e = b - a
            w = np.clip(np.sum((loc - a) * e, axis=1) / np.sum(e * e, axis=1), 0, 1)
            edges = int((np.linalg.norm(a + w[:, None] * e - loc, axis=-1) <= 32).sum())
            # binned chemistry at the nearest active voxel
            out_i = np.array([int(row[0]) for row in r["grid"]])
            centers = 11.52 * np.column_stack(
                [out_i % 21 - 10, out_i // 21 % 27 - 13, out_i // 567 - 8]
            )
            k = int(np.argmin(np.linalg.norm(centers - loc, axis=1)))
            row = r["grid"][k]
            ans.append(
                dict(
                    id=f,
                    t=t,
                    x=x,
                    y=y,
                    z=z,
                    B=B,
                    T=T,
                    bShare=B / (B + T),
                    FRC=which.sum(),
                    FDC=(which & fdc).sum(),
                    localEdges=edges,
                    nearFrc_um=d[cells[:, 0] == 4].min(),
                    meanLT=meanWithin(2),
                    meanTNF=meanWithin(3),
                    meanFdcState=meanWithin(0),
                    meanTension=meanWithin(4),
                    voxel=row[0],
                    cx=row[1],
                    c19=row[2],
                    c21=row[3],
                    bound=row[5],
                    flow=row[6],
                )
            )
    return ans


if __name__ == "__main__":
    rr = []
    for f in sorted(cache.glob("*.done")):
        fn = f.with_suffix(".local")
        if not fn.exists() or fn.stat().st_mtime < max(
            f.stat().st_mtime, Path(__file__).stat().st_mtime
        ):
            fn.write_text(json.dumps(locations(f.stem), default=int))
        rr += json.loads(fn.read_text())
    save("local", rr)
    for r in rr:
        if r["x"] == 48 and r["t"] in (0, 340):
            print(
                r["id"],
                r["t"],
                r["B"],
                r["T"],
                r["FRC"],
                r["FDC"],
                r["localEdges"],
                round(r["nearFrc_um"], 2),
                round(r["cx"], 2),
                round(r["bound"], 2),
            )
