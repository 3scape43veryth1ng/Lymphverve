"""Linear mixed graph discretization for a section or a volumetric lymph node."""

import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve


def positive_mean(offset, amplitude):
    """Exact cycle mean of max(0, offset + amplitude*cos(t))."""
    out = np.maximum(offset, 0.0)
    ix = np.abs(offset) < amplitude
    theta = np.arccos(-offset[ix] / amplitude[ix])
    out[ix] = (offset[ix] * theta + amplitude[ix] * np.sin(theta)) / np.pi
    return out


def solve(section, vascular, drainage, matrix, period=2.0, amplitude=0.30):
    # Dimensionless pressure. Edge flux in nodal volumes per 30 seconds.
    solid = section.get("volume", False)
    xy = np.array(section["xy"])[:, : 3 if solid else 2]
    i, j = np.array(section["edges"]).T
    n, m = len(xy), len(i)
    edges = np.arange(m)
    div = sp.coo_matrix(
        (np.r_[np.ones(m), -np.ones(m)], (np.r_[i, j], np.r_[edges, edges])),
        shape=(n, m),
    ).tocsr()
    degree = abs(div) @ np.ones(m)
    # A geometrical boundary proxy. Exclude missing neighbors around internal holes.
    from scipy.spatial import ConvexHull

    if solid:
        rim = np.array(section["inlet"]) > 0
        near = np.array(section["sinus"])
        shell = near[i] & near[j]
    else:
        hull = ConvexHull(xy)
        near = (xy @ hull.equations[:, :2].T + hull.equations[:, 2]).max(1) > -235
        rim = near & (degree < 6)
        shell = near[i] & near[j]
    dr = xy[j] - xy[i]
    dirs = dr / np.linalg.norm(dr, axis=1)[:, None]
    # Gradient of edge-velocity differences on the line graph, projected onto
    # each link direction. Reversing an edge changes its sign, never the physics.
    adjacent = (abs(div).T @ abs(div)).tocsr()
    adjacent.setdiag(0)
    adjacent.eliminate_zeros()
    viscous = sp.diags(adjacent @ np.ones(m))
    for d in dirs.T:
        viscous -= sp.diags(d) @ adjacent @ sp.diags(d)
    # Rim has no porous drag. Wall friction remains on both sides of the interface.
    drag = np.where(shell, 0.0, 22.0 + 40 * (matrix[i] + matrix[j]) / 2)
    resistance = sp.diags(3.0 + drag) + 0.7 * viscous
    # Distributed peripheral inlet, endothelium-weighted Starling exchange,
    # and independent low-pressure lymphatic outlets. No B/T region labels.
    inlet = 0.09 * rim.astype(float)
    if solid:
        inlet *= np.asarray(section["inlet"])
    lymph = 0.011 * drainage
    blood = 0.013 * vascular + 0.00035
    p_blood = 0.53
    sigma = 0.8
    oncotic = 0.55
    equivalent = p_blood - sigma * oncotic
    exchange = sp.diags(inlet + lymph + blood)

    def harmonic(k):
        mass = sp.diags(np.where(shell, 0.33, 0.08))
        momentum = (
            resistance + (1j * 2 * np.pi * k / period) * mass if k else resistance
        )
        b = inlet * (amplitude if k else 1.0) + (0 if k else blood * equivalent)
        system = sp.bmat([[momentum, -div.T], [div, exchange]], format="csc")
        sol = spsolve(system, np.r_[np.zeros(m), b])
        q, p = sol[:m], sol[m:]
        residual = np.max(np.abs(system @ sol - np.r_[np.zeros(m), b]))
        if residual > 1e-8:
            raise ValueError("Unbalanced fluid system")
        return q, p, residual

    q, p, r0 = harmonic(0)
    a, h, r1 = harmonic(1)
    forward = positive_mean(q, abs(a))
    back = positive_mean(-q, abs(a))
    outgoing = (
        positive_mean(lymph * p, lymph * abs(h))
        + positive_mean(blood * (p - equivalent), blood * abs(h))
        + positive_mean(inlet * (p - 1), inlet * abs(h - amplitude))
    )
    strength = (
        np.bincount(i, forward, minlength=n)
        + np.bincount(j, back, minlength=n)
        + outgoing
    )
    cfl = (strength * 2 + degree * section.get("diffusion", 0.024) + 0.018).max()
    assert cfl < 1 and np.max(np.abs(forward - back - q)) < 1e-10
    balance = {
        "inlet": inlet @ (1 - p),
        "lymph": lymph @ p,
        "blood": blood @ (p - equivalent),
    }
    error = balance["inlet"] - balance["lymph"] - balance["blood"]
    assert abs(error) < 1e-7
    audit = {
        **balance,
        "imbalance": error,
        "steadyResidual": r0,
        "harmonicResidual": r1,
        "maxCFL": cfl,
        "rim": int(rim.sum()),
        "rimLinks": int(shell.sum()),
        "bloodToTissueSites": int((p < equivalent).sum()),
        "periodSeconds": period,
        "pulseAmplitude": amplitude,
        "meanAbsoluteReversal": np.mean(forward + back - abs(q)),
    }

    def vec(x):
        return x.round(10).tolist()

    return {
        "forward": vec(forward),
        "back": vec(back),
        "loss": vec(outgoing),
        "pressure": vec(p),
        "amplitude": vec(abs(h)),
        "audit": audit,
    }
