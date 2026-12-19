"""Coarse-grained OpenMM Langevin pilot using validated mouse AlphaFold C-alpha coordinates."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import openmm as mm
from openmm import unit
from scipy.spatial import cKDTree


def dynamics(model, steps=250, seed=301, viscosity=2.5, platform="auto", salt=0.15):
    if not (steps > 0 and viscosity > 0 and salt >= 0 and seed > 0):
        raise ValueError("Invalid simulation parameters")
    names = [
        mm.Platform.getPlatform(i).getName()
        for i in range(mm.Platform.getNumPlatforms())
    ]
    if platform == "auto":
        platform = next(
            name for name in ["CUDA", "OpenCL", "CPU", "Reference"] if name in names
        )
    p = np.array(model["xyz"], float) * 0.1
    p -= p.mean(axis=0)
    conf = np.array(model["confidence"])
    seq = model["seq"]
    if len(p) != len(seq) or len(p) != len(conf):
        raise ValueError("Shape mismatch")
    system = mm.System()
    bonds = mm.HarmonicBondForce()
    for i in range(len(p)):
        system.addParticle(110.0)
        if i:
            bonds.addBond(i - 1, i, float(np.linalg.norm(p[i] - p[i - 1])), 4400.0)
    system.addForce(bonds)
    nb = mm.CustomNonbondedForce("1.78*q1*q2*exp(-kappa*r)/r+0.28*(0.33/r)^12")
    nb.addPerParticleParameter("q")
    nb.addGlobalParameter("kappa", float(np.sqrt(salt) / 0.31))
    nb.setNonbondedMethod(mm.CustomNonbondedForce.CutoffNonPeriodic)
    nb.setCutoffDistance(1.8)
    for i, aa in enumerate(seq):
        nb.addParticle([1.0 if aa in "RK" else -1.0 if aa in "DE" else 0.0])
        if i:
            nb.addExclusion(i - 1, i)
    system.addForce(nb)
    native = mm.CustomBondForce("eps*((d/r)^12-2*(d/r)^6)")
    for k in ("d", "eps"):
        native.addPerBondParameter(k)
    for i, j in sorted(cKDTree(p).query_pairs(1.1)):
        if j - i > 1:
            native.addBond(
                i,
                j,
                [
                    float(np.linalg.norm(p[i] - p[j])),
                    max(0.1, min(conf[i], conf[j]) * 0.012),
                ],
            )
    system.addForce(native)
    integ = mm.LangevinMiddleIntegrator(
        310 * unit.kelvin, 2 * viscosity / unit.picoseconds, 0.005 * unit.picoseconds
    )
    integ.setRandomNumberSeed(seed)
    opts = {"Threads": "1"} if platform == "CPU" else {}
    context = mm.Context(system, integ, mm.Platform.getPlatformByName(platform), opts)
    context.setPositions(p * unit.nanometer)
    context.setVelocitiesToTemperature(310 * unit.kelvin, seed)
    xyz = []
    records = []
    for n in range(steps + 1):
        if n % 25 == 0 or n == steps:
            state = context.getState(getEnergy=True, getPositions=True)
            q = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            q -= q.mean(axis=0)
            u, _, v = np.linalg.svd(q.T @ p)
            u[:, -1] *= np.sign(np.linalg.det(u @ v))
            q = q @ u @ v
            rg = np.sqrt(np.mean(np.sum(q * q, axis=1)))
            rmsd = np.sqrt(np.mean(np.sum((p - q) ** 2, axis=1)))
            diffusion = (
                1.380649e-23
                * 310
                * 1e12
                / (6 * np.pi * viscosity * 1e-3 * rg * np.sqrt(5 / 3) * 1e-9)
            )
            energy = state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
            records.append([n * 0.005, energy, rg, rmsd, diffusion])
            xyz.append(q)
        if n < steps:
            integ.step(1)
    if not np.isfinite(records).all():
        raise ValueError("Invalid integration")
    return platform, np.array(xyz), np.array(records)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--models", type=Path, default=Path("organ/mouse-af.json"))
    p.add_argument("--genes", nargs="+", default=["Mapk1", "Akt1", "Ptk2"])
    p.add_argument("--platform", default="auto")
    p.add_argument("--seed", type=int, default=301)
    p.add_argument("--steps", type=int, default=250)
    p.add_argument("--viscosity", type=float, default=2.5)
    p.add_argument("--salt", type=float, default=0.15)
    args = p.parse_args()
    models = json.loads(args.models.read_text())
    keys = {a["name"] for a in models}
    genes = keys if args.genes == ["all"] else set(args.genes)
    if genes - keys:
        raise ValueError("Missing mouse coordinates " + str(genes - keys))
    summary = []
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(args.output, "w") as file:
        file.attrs["credit"] = "Lymphverve was created by Hyeonjun Jeon (KAIST)."
        for m in models:
            if m["name"] not in genes:
                continue
            platform, coords, records = dynamics(
                m, args.steps, args.seed, args.viscosity, args.platform, args.salt
            )
            g = file.create_group(m["uid"])
            g.attrs.update(
                {
                    "gene": m["name"],
                    "platform": platform,
                    "seed": args.seed,
                    "salt_M": args.salt,
                    "viscosity_mPa_s": args.viscosity,
                }
            )
            g.create_dataset("xyz_nm", data=coords, compression="gzip")
            g.create_dataset("time_ps_energy_kJmol_Rg_nm_RMSD_nm_D_um2s", data=records)
            summary.append(
                {
                    "accession": m["uid"],
                    "gene": m["name"],
                    "platform": platform,
                    "residues": len(m["seq"]),
                    "duration_ps": records[-1, 0],
                    "rmsd_nm": records[-1, 3],
                    "mean_D_um2s": float(records[:, 4].mean()),
                }
            )
            print(summary[-1], flush=True)
    args.output.with_suffix(".json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
