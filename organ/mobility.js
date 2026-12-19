import { centered, rg, diffusion } from './molecule.js'
// First passage from the centre of a 3D sphere to an absorbing surface.
// Jacobi transformation avoids cancellation for short times.
export function firstPassage(D, R, t) {
  if (!(D > 0 && R > 0 && t >= 0)) throw Error('Invalid diffusive scales')
  const x = (D * t) / (R * R)
  if (!x) return 0
  if (x < 0.08) {
    let s = 0
    for (let n = 0; n < 5; n++) s += Math.exp(-((n + 0.5) ** 2) / x)
    return Math.min(1, (2 * s) / Math.sqrt(Math.PI * x))
  }
  let survival = 0
  for (let n = 1; n <= 12; n++) survival += (n % 2 ? 2 : -2) * Math.exp(-(Math.PI ** 2) * n * n * x)
  return Math.max(0, Math.min(1, 1 - survival))
}
const cache = new WeakMap()
export function mobility(p, { mu = 2.5, T = 310, ms = 50, R = null } = {}) {
  if (!cache.has(p)) cache.set(p, rg(centered(p.xyz)))
  const Rg = cache.get(p)
  const Rh = Math.sqrt(5 / 3) * Rg * 0.1,
    D = diffusion(Rh, mu, T)
  return {
    gene: p.name,
    uniprot: p.uid,
    residues: p.seq.length,
    Rg_A: Rg,
    Rh_sphere_nm: Rh,
    viscosity_mPas: mu,
    temperature_K: T,
    D_um2_s: D,
    cell_R_um: R,
    meanTransit_ms: R ? (1000 * R ** 2) / (6 * D) : null,
    horizon_ms: ms,
    probability: R ? firstPassage(D, R, ms * 0.001) : null,
  }
}
