import { Random } from '../mouse/simulation.js'
import { clamp } from './anatomy.js'
const charge = (x) => (x === 'D' || x === 'E' ? -1 : x === 'K' || x === 'R' ? 1 : 0)
export const diffusion = (Rnm, viscosity, T = 310) =>
  ((1.380649e-23 * T) / (6 * Math.PI * viscosity * 1e-3 * Rnm * 1e-9)) * 1e12
const square = (a, b) => (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
export function centered(xyz) {
  const o = [0, 0, 0]
  for (const p of xyz) for (let j = 0; j < 3; j++) o[j] += p[j] / xyz.length
  return xyz.map((p) => p.map((x, j) => x - o[j]))
}
export const rg = (p) => Math.sqrt(p.reduce((r, v) => r + square(v, [0, 0, 0]), 0) / p.length)
// Near-native overdamped dynamics, lengths in Å. Energies expressed in kBT at 310 K.
// A charged test bead samples the outside of the fold. No binding or activity inference.
export class Dynamics {
  constructor(model, seed = 301) {
    const { xyz, seq, confidence } = model
    this.model = model
    this.rng = new Random(seed)
    this.start = centered(xyz)
    this.p = this.start.map((v) => v.slice())
    this.n = this.p.length
    const top = this.p.reduce((a, b) => (a[0] > b[0] ? a : b))
    this.p.push([top[0] + 7, top[1], top[2]])
    this.f = this.p.map(() => [0, 0, 0])
    this.ticks = 0
    this.links = []
    for (let j = 1; j < this.n; j++)
      for (let i = 0; i < j; i++) {
        const d2 = square(this.p[i], this.p[j])
        const q = charge(seq[i]) * charge(seq[j])
        if (d2 >= 121 && (!q || d2 > 324)) continue
        const conf = clamp(Math.min(confidence[i], confidence[j]) * 0.01, 0.1, 1)
        // Backbone springs, nonlocal 12–6 potential minima at native distances.
        this.links.push([
          i,
          j,
          Math.sqrt(d2),
          j - i === 1 ? 34 : j - i === 2 ? 6 : 0,
          d2 < 121 ? 0.48 * conf : 0,
          q,
        ])
      }
  }
  step({ mu = 2.5, T = 310, salt = 0.15, probe = 1 } = {}) {
    const { p, f, n, rng: r } = this
    for (const a of f) a.fill(0)
    const screen = Math.sqrt(salt) / (3.04 * Math.sqrt(T / 298))
    const pair = (i, j, d0, spring, eps, q) => {
      const a = p[i],
        b = p[j]
      const x = b[0] - a[0],
        y = b[1] - a[1],
        z = b[2] - a[2]
      const d = Math.max(0.1, Math.sqrt(x * x + y * y + z * z))
      let g = spring * (d - d0)
      if (eps && !spring) {
        const t = (d0 / d) ** 6
        g += (12 * eps * t * (1 - t)) / d
      }
      if (q) g -= (7.1 * q * Math.exp(-screen * d) * (screen + 1 / d)) / d
      g = clamp(g, -50, 50) / d
      const A = f[i],
        B = f[j]
      A[0] += x * g
      B[0] -= x * g
      A[1] += y * g
      B[1] -= y * g
      A[2] += z * g
      B[2] -= z * g
      return d
    }
    for (const link of this.links) pair(...link)
    this.nearest = Infinity
    for (let i = 0; i < n; i++) {
      const d = pair(i, n, 6.4, 0, 0.18, charge(this.model.seq[i]) * probe)
      this.nearest = Math.min(this.nearest, d)
    }
    // Einstein relation in reduced time. Same mobility rescales drift and noise.
    const mobility = 0.0016 / mu,
      sigma = Math.sqrt((2 * mobility * T) / 310)
    const offset = [0, 0, 0]
    for (let i = 0; i <= n; i++)
      for (let j = 0; j < 3; j++) {
        p[i][j] += f[i][j] * mobility + sigma * r.norm()
        if (i < n) offset[j] += p[i][j] / n
      }
    for (const a of p) for (let j = 0; j < 3; j++) a[j] -= offset[j]
    this.ticks++
  }
  stats({ mu = 2.5, T = 310 } = {}) {
    const points = this.p.slice(0, this.n),
      R = rg(points)
    const rms = Math.sqrt(points.reduce((r, p, i) => r + square(p, this.start[i]), 0) / this.n)
    const D = diffusion(Math.sqrt(5 / 3) * R * 0.1, mu, T)
    return { Rg_A: R, centered_RMS_A: rms, D_um2_s: D, minProbe_A: this.nearest, steps: this.ticks }
  }
}
const letters = Object.fromEntries(
  'ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL SEC'
    .split(' ')
    .map((k, j) => [k, 'ARNDCEQGHILKMFPSTWYVU'[j]]),
)
export function cif(text, refs) {
  const get = (key) =>
    text
      .split('_ma_target_ref_db_details.' + key)
      .at(1)
      ?.trim()
      .split(/\s/)[0]
  const uid = get('db_accession'),
    rec = refs.find((a) => a.accession === uid)
  if (!rec || get('ncbi_taxonomy_id') !== '10090' || !text.includes('AF-' + uid + '-F1'))
    throw Error('Check mouse AFDB single-chain and kinase IDs.')
  const lines = text.split(/\r?\n/)
  const keys = lines.filter((x) => x.startsWith('_atom_site.')).map((x) => x.trim().slice(11))
  const pos = (k) => keys.indexOf(k)
  let seq = ''
  const xyz = [],
    confidence = []
  for (const line of lines) {
    if (!line.startsWith('ATOM ')) continue
    const r = line.split(/\s+/)
    if (r[pos('label_atom_id')] !== 'CA') continue
    const p = ['x', 'y', 'z'].map((k) => +r[pos('Cartn_' + k)]),
      v = +r[pos('B_iso_or_equiv')]
    if (
      !p.every((x) => Number.isFinite(x) && Math.abs(x) < 10000) ||
      !(v >= 0 && v <= 100) ||
      +r[pos('label_seq_id')] !== seq.length + 1
    )
      throw Error('Invalid Cα coordinates or pLDDT')
    xyz.push(p)
    confidence.push(v)
    seq += letters[r[pos('label_comp_id')]] || 'X'
  }
  if (xyz.length < 12 || xyz.length > 5000) throw Error('Expected 12–5,000 Cα atoms.')
  return { uid, seq, name: rec.gene, xyz, confidence }
}
