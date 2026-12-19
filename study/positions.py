"""Export the B/T positions underlying the observed transfers as compressed CSV."""

from local import *

header = (
    "trial,minute,cell_id,type,material_x_um,material_y_um,material_z_um,scale_ratio\n"
)
folder = Path("study/coordinates")
folder.mkdir(exist_ok=True)
for f in sorted(cache.glob("*.done")):
    name = f.stem
    output = folder / (name + ".csv.gz")
    if output.exists() and output.stat().st_mtime > max(
        p.stat().st_mtime for p in (raw / name).glob("*.gz")
    ):
        continue
    main = name in [native(301), native(302)]
    minutes = [0] + (list(range(240, 421, 10)) if main else list(range(300, 361, 10)))
    if main:
        minutes = sorted(set(minutes + list(range(320, 361))))
    with gzip.GzipFile(output, "wb", mtime=0, compresslevel=3) as z:
        z.write(header.encode())
        for t in minutes:
            data = frame(name, t)
            scale = data["m"]["volume"] ** (1 / 3)
            z.write(
                "".join(
                    f"{name},{t},{uid},{'B' if v else 'T'},{x * 0.36},{y * 0.36},{q * 0.36},{scale}\n"
                    for v, x, y, q, uid, *_ in data["rows"]
                    if v < 2
                ).encode()
            )
    print(output, flush=True)
