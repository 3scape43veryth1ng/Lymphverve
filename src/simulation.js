import atlas from '../data/atlas.json' with { type: 'json' }
import { DT, H, M, Grid, clamp, flow, transport, zone, radius2, shifts } from './flow.js'
export { atlas }
export const types = [
  'T 세포',
  'B 세포',
  '수지상세포',
  '대식세포',
  '형질세포',
  '기질·내피세포',
  'NK 세포',
]
export const codes = ['T', 'B', 'DC', 'MAC', 'PC', 'STR', 'NK']
export const colors = ['#43e5e0', '#b294ff', '#ffbb58', '#ff728d', '#7eabff', '#96da87', '#fc91d8']
export const defaults = {
  dp: 15,
  mu: 1,
  k: 8,
  diff: 1,
  noise: 1,
  taxis: 1,
  adh: 0.5,
  source: 1,
  seed: 42,
  n: 5200,
  mix: false,
}
export const genes = [...atlas.genes, 'FOS', 'EGR1', 'SOCS3', 'NFKBIA']
export const signalNames = ['ERK1/2', 'AKT', 'STAT3', 'NF-κB', 'LCK']
export const grid = new Grid()
const spots = Array.from({ length: 10 }, () => [])
atlas.spots.forEach((s, i) => spots[s[3]].push(i))
const regions = [[1, 1, 1, 1, 3, 5], [4, 4, 4, 4, 6, 5], [8], [0, 0, 0, 7, 9], [2, 2, 6, 9]]
export const baseFrac = regions.map((clusters) => {
  let p = new Float64Array(7)
  for (const c of clusters)
    for (const id of spots[c])
      for (let t = 0; t < 7; t++)
        p[t] += atlas.spots[id][4 + t] / (10000 * spots[c].length * clusters.length)
  return p
})
export class Random {
  constructor(seed) {
    this.seed = seed >>> 0
    this.spare = null
  }
  next() {
    let t = (this.seed = (this.seed + 0x6d2b79f5) >>> 0)
    t = Math.imul(t ^ (t >>> 15), t | 1)
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61)
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296
  }
  norm() {
    if (this.spare !== null) {
      const z = this.spare
      this.spare = null
      return z
    }
    const a = 6.28318530718 * this.next(),
      r = Math.sqrt(-2 * Math.log(1 - this.next()))
    this.spare = r * Math.sin(a)
    return r * Math.cos(a)
  }
  pick(arr) {
    return arr[Math.floor(this.next() * arr.length)]
  }
}
// Output is an ensemble prediction of local log1p cluster means; NOT raw RNA counts.
export function predict(frac) {
  const {
      nets,
      norm: [x0, xs, y0, ys],
    } = atlas.model,
    mean = new Float64Array(y0.length),
    sd = mean.slice()
  const x = x0.map((a, i) => clamp((frac[i] - a) / xs[i], -4, 4))
  for (const [A, B, b, c] of nets) {
    const hidden = b.slice(),
      out = c.slice()
    for (let i = 0; i < x.length; i++) for (let j = 0; j < b.length; j++) hidden[j] += A[i][j] * x[i]
    for (let j = 0; j < b.length; j++) {
      const h = Math.tanh(hidden[j])
      for (let k = 0; k < c.length; k++) out[k] += h * B[j][k]
    }
    for (let k = 0; k < c.length; k++) {
      const a = Math.max(0, out[k] * ys[k] + y0[k])
      mean[k] += a / nets.length
      sd[k] += (a * a) / nets.length
    }
  }
  for (let k = 0; k < sd.length; k++) sd[k] = Math.sqrt(Math.max(0, sd[k] - mean[k] ** 2))
  return { mean, sd }
}
const radii = [4.4, 4.8, 7.4, 8, 6, 6.5, 5],
  vel = [0.18, 0.116, 0.053, 0.032, 0.046, 0, 0.145]
const receptors = [
  [1, 0.11],
  [0.21, 1],
  [0.85, 0.03],
  [0.15, 0.09],
  [0.06, 0.2],
  [0, 0],
  [0.25, 0.04],
]
const zeros = () => new Float64Array(M)
const stepRelax = (x, target, tau) => x + (target - x) * (1 - Math.exp(-DT / tau))
const occ = (c, k) => c / (k + c)
export function spawn(cfg, custom) {
  const r = new Random(cfg.seed),
    cells = [],
    n = custom?.length ?? cfg.n
  for (let i = 0; i < n; i++) {
    let x, y, z
    if (custom) ({ x, y, z } = custom[i])
    else
      do {
        x = 530 * r.next() - 265
        y = 694 * r.next() - 347
        z = 390 * r.next() - 195
      } while (radius2(x, y, z) > 0.945)
    const reg = zone(x, y, z),
      spot = r.pick(spots[r.pick(regions[reg])]),
      s = atlas.spots[spot]
    let t = 0,
      q = r.next() * 10000
    while (t < 6 && (q -= s[t + 4]) > 0) t++
    if (custom) t = custom[i].t
    const rad = radii[t] * (0.92 + 0.16 * r.next())
    cells.push({
      x,
      y,
      z,
      x0: x,
      y0: y,
      z0: z,
      id: i,
      t,
      spot,
      reg,
      rad,
      ux: r.norm(),
      uy: r.norm(),
      uz: r.norm(),
      fx: 0,
      fy: 0,
      fz: 0,
      contacts: 0,
      speed: 0,
      path: 0,
      idx: grid.at(x, y, z),
      signal: [0, 0, 0, 0, 0],
      rna: [0, 0, 0, 0],
      ligand: [0, 0, 0],
      recept: [0, 0],
      rho: 0,
    })
  }
  if (cfg.mix && !custom) {
    // Shuffle positions only. Common random numbers for subsequent trajectories.
    const movable = cells.filter((c) => c.t !== 5)
    for (let j = movable.length - 1; j > 0; j--) {
      const a = movable[j],
        b = movable[Math.floor(r.next() * (j + 1))]
      for (const key of ['x', 'y', 'z', 'x0', 'y0', 'z0', 'reg', 'idx', 'spot']) {
        const tmp = a[key]
        a[key] = b[key]
        b[key] = tmp
      }
    }
  }
  return cells
}
const bin = (x, y, z) =>
  Math.floor((x + 320) / 22) + 32 * (Math.floor((y + 398) / 22) + 40 * Math.floor((z + 242) / 22))
const offsets = []
for (let i = -1; i <= 1; i++)
  for (let j = -1; j <= 1; j++) for (let k = -1; k <= 1; k++) offsets.push(i + 32 * j + 1280 * k)
// Passive tracer diagnostic with a separate random stream. This Monte Carlo
// ensemble illustrates transport, it is never added back into the concentration field.
export class Tracers {
  constructor(sim) {
    this.rng = new Random(sim.cfg.seed ^ 91581)
    this.points = Array.from({ length: 540 }, (_, j) => {
      const i = this.rng.pick(grid.free),
        p = grid.pos[i].slice()
      return { species: j % 3, p, tail: [p] }
    })
  }
  step(sim) {
    const { rng } = this
    for (const t of this.points) {
      const D = ([14, 20, 23][t.species] * sim.cfg.diff) / sim.cfg.mu
      const sigma = Math.sqrt(2 * D * DT)
      const p = t.p.map((x, k) => x + DT * grid.sample(sim.hyd.v[k], ...t.p) + sigma * rng.norm())
      if (radius2(...p) < 0.995) t.p = p
      if (grid.port[grid.at(...t.p)] === -1 && sim.cfg.dp > 0) {
        t.p = grid.pos[rng.pick((this.inlets ??= grid.active.filter((i) => grid.port[i] === 1)))].slice()
        t.tail = []
      }
      t.tail.push(t.p)
      if (t.tail.length > 5) t.tail.shift()
    }
  }
}
export class Simulation {
  constructor(cfg = {}, custom = null) {
    this.cfg = { ...defaults, ...cfg }
    this.custom = custom
    this.time = 0
    this.rng = new Random(this.cfg.seed ^ 74312)
    this.cells = spawn(this.cfg, custom)
    this.head = new Int32Array(32 * 40 * 24)
    this.next = new Int32Array(this.cells.length)
    this.hyd = flow(grid, this.cfg.k, this.cfg.dp, this.cfg.mu)
    this.c = [zeros(), zeros(), zeros()]
    this.bound = zeros()
    this.tmp = zeros()
    this.pop = Array.from({ length: 7 }, zeros)
    this.total = zeros()
    this.src = [zeros(), zeros(), zeros()]
    this.updatePop()
    // Quasi-stationary initial ligand bath with stationary cellular sources.
    for (let j = 0; j < 75; j++) this.chem()
    this.forces()
    for (let j = 0; j < 25; j++) for (const c of this.cells) this.signals(c)
    this.history = [this.metrics()]
  }
  set(key, value) {
    this.cfg[key] = value
    if (key === 'adh') this.forces()
    if (key === 'k') this.hyd = flow(grid, value, this.cfg.dp, this.cfg.mu)
    if (key === 'dp' || key === 'mu') this.hyd.scale(this.cfg.dp, this.cfg.mu)
  }
  updatePop() {
    for (const a of [...this.pop, ...this.src, this.total]) a.fill(0)
    for (const c of this.cells) {
      const i = (c.idx = grid.at(c.x, c.y, c.z))
      c.reg = zone(c.x, c.y, c.z)
      this.pop[c.t][i]++
      this.total[i]++
      // stromal sources are prescribed, motile-cell distribution is free
      if (c.t === 5) {
        this.src[0][i] += c.reg === 0 ? 0.095 : 0.009
        this.src[1][i] += c.reg === 1 || c.reg === 2 ? 0.17 : 0.003
      }
      if (c.t === 2 || c.t === 3) this.src[2][i] += 0.014 + 0.026 * c.signal[3]
    }
    this.cache = new Map()
  }
  chem() {
    const { diff, mu, source } = this.cfg
    for (let k = 0; k < 3; k++) {
      // Empirical hindered diffusivities scaled by inverse viscosity (Stokes-Einstein).
      const D = ([14, 20, 23][k] * diff) / mu
      const n = Math.ceil((DT * ((6 * D) / H ** 2 + (6 * this.hyd.max) / H + 0.04)) / 0.84)
      const c = this.c[k],
        s = this.src[k],
        dt = DT / n
      for (let m = 0; m < n; m++) {
        transport(grid, this.hyd, c, this.tmp, D, dt)
        for (const i of grid.active) {
          let v = c[i],
            sink = (0.003 + 0.00035 * this.total[i]) * v
          if (k === 0) {
            const exchange = 0.008 * v * (1 - this.bound[i] / 5) - 0.003 * this.bound[i]
            this.bound[i] += dt * (exchange - 0.0008 * this.bound[i])
            sink += exchange
          }
          const basal =
            k === 0 && grid.zone[i] === 0
              ? 0.003
              : k === 1 && (grid.zone[i] === 1 || grid.zone[i] === 2)
                ? 0.008
                : 0
          c[i] = Math.max(0, v + dt * ((s[i] + basal) * source - sink))
        }
      }
    }
  }
  forces() {
    const a = this.cells,
      h = this.head,
      n = this.next,
      adh = this.cfg.adh
    h.fill(-1)
    this.pairs = 0
    for (let j = 0; j < a.length; j++) {
      const c = a[j],
        key = bin(c.x, c.y, c.z)
      c.fx = c.fy = c.fz = c.contacts = 0
      for (const off of offsets)
        for (let i = h[key + off]; i >= 0; i = n[i]) {
          const b = a[i],
            x = c.x - b.x,
            y = c.y - b.y,
            z = c.z - b.z,
            r = b.rad + c.rad,
            d2 = x * x + y * y + z * z
          if (d2 > (r + 4) ** 2) continue
          const l = Math.sqrt(d2) || 0.001,
            over = r - l
          if (over > -2) {
            this.pairs++
            c.contacts += b.t === 2 || b.t === 3 ? 1 : 0.24
            b.contacts += c.t === 2 || c.t === 3 ? 1 : 0.24
          }
          const f = (over > 0 ? 0.072 * over ** 1.5 : -adh * 0.035 * Math.sin(-over * 0.785398)) / l
          c.fx += x * f
          c.fy += y * f
          c.fz += z * f
          b.fx -= x * f
          b.fy -= y * f
          b.fz -= z * f
        }
      n[j] = h[key]
      h[key] = j
    }
  }
  signals(c) {
    const { t, signal: s, ligand: l, recept: r, rna } = c
    for (let k = 0; k < 3; k++) l[k] = grid.sample(this.c[k], c.x, c.y, c.z)
    const b = grid.sample(this.bound, c.x, c.y, c.z)
    r[0] = stepRelax(r[0], occ(l[0] + 0.25 * b, 1.4) * receptors[t][0], 9)
    r[1] = stepRelax(r[1], occ(l[1], 1.2) * receptors[t][1], 11)
    const contact = occ(c.contacts, 0.55),
      lig = clamp(r[0] + r[1]),
      il = occ(l[2], 0.72)
    const strain = occ(Math.hypot(c.fx, c.fy, c.fz), 0.09)
    s[4] = stepRelax(s[4], t === 0 ? contact * 0.8 : 0, 7)
    const co = t === 0 ? s[4] : contact * 0.44
    s[0] = stepRelax(s[0], clamp(0.69 * lig + 0.35 * co + 0.14 * strain) / (1 + 0.22 * rna[1]), 18)
    s[1] = stepRelax(s[1], clamp(0.63 * lig + 0.21 * il + 0.25 * co), 24)
    s[2] = stepRelax(s[2], il / (1 + 0.6 * rna[2]), 32)
    s[3] = stepRelax(
      s[3],
      clamp(0.35 * lig + 0.31 * il + 0.34 * contact + 0.18 * strain) / (1 + 0.7 * rna[3]),
      39,
    )
    const h = (x) => (x * x) / (0.25 + x * x)
    rna[0] = stepRelax(rna[0], h(s[0]), 130)
    rna[1] = stepRelax(rna[1], h(0.65 * s[0] + 0.35 * s[1]), 170)
    rna[2] = stepRelax(rna[2], h(s[2]), 230)
    rna[3] = stepRelax(rna[3], h(s[3]), 185)
  }
  move(c) {
    if (c.t === 5) return
    const { mu, noise, taxis } = this.cfg,
      r = this.rng,
      t = c.t,
      i = c.idx
    const a = 0.956,
      b = 0.29337
    c.ux = a * c.ux + b * r.norm()
    c.uy = a * c.uy + b * r.norm()
    c.uz = a * c.uz + b * r.norm()
    const rho = (c.rho = this.total[i] / 12),
      drag = (1 + 0.4 * rho) * mu
    const v = (vel[t] * (1 - 0.42 * occ(c.contacts, 1))) / (1 + 0.28 * rho),
      z0 = v / (Math.hypot(c.ux, c.uy, c.uz) || 1)
    // kBT/(6πμa) at 310 K, reduced by matrix hindrance. Independent of active OU polarity.
    const sigma = noise * Math.sqrt((2 * DT * 0.227 * 0.12) / (c.rad * drag))
    let dx = 0,
      dy = 0,
      dz = 0
    for (let axis = 0; axis < 3; axis++) {
      const d = shifts[axis],
        j = grid.mask[i + d] ? i + d : i,
        k = grid.mask[i - d] ? i - d : i
      let bias = 0
      for (let m = 0; m < 2; m++) {
        const f = this.c[m],
          dg = f[j] - f[k] + (m === 0 ? 0.25 * (this.bound[j] - this.bound[k]) : 0)
        bias += (receptors[t][m] * dg) / (0.45 + f[i])
      }
      const f = axis === 0 ? c.fx : axis === 1 ? c.fy : c.fz,
        u = axis === 0 ? c.ux : axis === 1 ? c.uy : c.uz
      const drift =
        0.065 * this.hyd.v[axis][i] +
        z0 * u +
        clamp(f, -0.9, 0.9) / drag +
        v * taxis * Math.tanh(2.7 * bias) * (0.45 + c.signal[1])
      const delta = DT * drift + sigma * r.norm()
      if (axis === 0) dx = delta
      else if (axis === 1) dy = delta
      else dz = delta
    }
    if (radius2(c.x + dx, c.y + dy, c.z + dz) > 0.966) {
      c.ux *= -1
      c.uy *= -1
      c.uz *= -1
      dx = dy = dz = 0
    }
    c.x += dx
    c.y += dy
    c.z += dz
    c.speed = Math.sqrt(dx * dx + dy * dy + dz * dz) / DT
    c.path += c.speed * DT
  }
  step() {
    this.chem()
    for (const c of this.cells) {
      this.signals(c)
      this.move(c)
    }
    this.time += DT
    this.updatePop()
    this.forces()
    if (this.time % 10 === 0) this.history.push(this.metrics())
  }
  prediction(cell) {
    const i = cell.idx
    if (!this.cache.has(i)) {
      const frac = new Float64Array(7)
      let sum = 0
      for (let t = 0; t < 7; t++) {
        let n = 0
        for (const dx of [-1, 0, 1])
          for (const dy of [-1, 0, 1])
            for (const dz of [-1, 0, 1]) {
              const j = i + dx + dy * shifts[1] + dz * shifts[2]
              n += this.pop[t][j] / (1 + dx * dx + dy * dy + dz * dz)
            }
        frac[t] = n + 6 * baseFrac[grid.zone[i]][t]
        sum += frac[t]
      }
      this.cache.set(i, predict(frac.map((x) => x / sum)))
    }
    return this.cache.get(i)
  }
  expression(c, g) {
    return g < 26 ? this.prediction(c).mean[g] : c.rna[g - 26]
  }
  metrics() {
    let b = 0,
      bf = 0,
      t = 0,
      tp = 0,
      d = 0,
      e = 0,
      f = 0,
      m = 0
    for (const c of this.cells) {
      if (c.t === 1) {
        b++
        if (c.reg === 1 || c.reg === 2) bf++
      }
      if (c.t === 0) {
        t++
        if (c.reg === 0) tp++
      }
      if (c.t !== 5) {
        d += (c.x - c.x0) ** 2 + (c.y - c.y0) ** 2 + (c.z - c.z0) ** 2
        m++
      }
      e += c.signal[0]
      f += c.rna[0]
    }
    const n = this.cells.length
    return {
      time: this.time,
      b: b ? (100 * bf) / b : null,
      t: t ? (100 * tp) / t : null,
      msd: m ? d / m : null,
      erk: e / n,
      fos: f / n,
      pairs: this.pairs,
    }
  }
}
