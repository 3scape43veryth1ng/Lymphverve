"""Numerical sensitivity analysis of one published day-0 DAPI panel, no image redistribution."""

from pathlib import Path
import fitz, numpy as np, hashlib, sys, json
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

src = Path(sys.argv[1])
f = fitz.open(src)
p = f[2]
im = next(t for t in p.get_image_info(xrefs=True) if t["xref"] == 221)
img = fitz.Pixmap(f, im["xref"])
assert img.width == img.height == 104 and img.n == 1
scale = next(
    q["rect"].width
    for q in p.get_drawings()
    if 162 < q["rect"].x0 < 163 and 142 < q["rect"].y0 < 143
)
um = (im["bbox"][2] - im["bbox"][0]) * 25 / scale / 104
a = np.frombuffer(img.samples, np.uint8).reshape(104, 104).astype(float)
rows = []
for sigma in [1.0, 1.2, 1.4]:
    sm = gaussian_filter(a, sigma)
    for radius in [1, 2, 3]:
        pts = np.column_stack(
            np.nonzero(
                (sm == maximum_filter(sm, 2 * radius + 1))
                & (sm > np.percentile(sm, 40))
            )
        )
        keep = (pts.min(1) >= 2) & (pts.max(1) < 102)
        dist = cKDTree(pts).query(pts, k=2)[0][keep, 1] * um
        rows.append(
            dict(
                sigma=sigma,
                radius=radius,
                n=int(keep.sum()),
                areaDensity=float(keep.sum() / (100 * um) ** 2 * 1e6),
                nearest=float(np.median(dist)),
            )
        )
print(rows)
out = dict(
    sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
    file=src.name,
    panel="Fig 2b, Day 0 DAPI",
    scaleBarPt=scale,
    umPerPixel=um,
    rows=rows,
)
Path(__file__).with_name("packing.json").write_text(json.dumps(out, indent=2))
