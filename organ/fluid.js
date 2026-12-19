import { flow, transport, shifts } from '../mouse/flow.js'
import { grid8 as g, clamp, M, H, radius2 } from './anatomy.js'
import { Random } from '../mouse/simulation.js'
const field = () => new Float64Array(M)
export const diffusivity = [13, 20, 17, 23]
export const cytokines = ['CXCL13', 'CCL19', 'CCL21', 'IL-7']
export class Fluid {
  constructor(cfg) {
    this.cfg = cfg
    this.c = diffusivity.map(field)
    this.sources = diffusivity.map(field)
    this.bound = field()
    this.work = field()
    this.K = field()
    this.n = field()
    this.b = field()
    this.t = field()
    this.f = field()
    this.gradient = Array.from({ length: 6 }, field)
    this.count = 0
    this.dilution = 1
    this.updates = 0
    this.rng = new Random(cfg.seed ^ 0x3167)
    this.traces = Array.from({ length: 264 }, (_, j) => ({
      idx: j % 4,
      p: g.pos[this.rng.pick(j < 14 ? g.inlets : g.active)].slice(),
    }))
  }
  occupancy(cells, nodes) {
    this.n.fill(0)
    this.b.fill(0)
    this.t.fill(0)
    this.f.fill(0)
    for (const a of cells) {
      const i = a.i
      this.n[i]++
      if (a.t === 0) this.t[i]++
      if (a.t === 1) this.b[i]++
    }
    for (const a of nodes) this.f[a.i] += 1 + 2.5 * a.traction
  }
  solve(scale, weight) {
    const cfg = this.cfg,
      h = H * scale
    // Density and FRC tension change local drag. Normalisation is per material volume.
    for (const i of g.active) {
      let n = this.n[i] * 2,
        f = this.f[i] * 2,
        N = 2
      for (const d of shifts)
        for (let j = i - d; j <= i + d; j += 2 * d)
          if (g.mask[j]) {
            n += this.n[j]
            f += this.f[j]
            N++
          }
      const rho = (weight * n) / (N * h ** 3 * 0.0023367)
      this.K[i] = clamp(Math.exp(0.46 * (1 - rho) - (0.38 * f) / N), 0.28, 1.8)
    }
    this.modifyPermeability?.()
    const o = (this.hyd = flow(g, cfg.k, cfg.dp, cfg.mu, this.K, {
      spacing: h,
      exchange: cfg.absorb * 0.023 * (this.exchangeFactor ?? 1),
    }))
    this.updates++
    let peak = 0
    const outgoing = field()
    for (let e = 0; e < g.L; e++) {
      const u = o.u[e]
      outgoing[u >= 0 ? g.i[e] : g.j[e]] += Math.abs(u)
    }
    for (const i of g.active) peak = Math.max(peak, outgoing[i] + Math.max(0, -o.net[i]))
    this.peak = peak
    this.solveScale = scale
    this.balance = Math.abs(o.influx - o.outflux - o.absorbed) / Math.max(1e-10, o.influx)
  }
  deposit(nodes, w19, volume) {
    const [cx, r19, r21, il] = this.sources
    for (const v of this.sources) v.fill(0)
    for (const a of nodes) {
      const i = a.i
      cx[i] += (0.33 * a.cx) / volume
      r19[i] += (0.19 * w19 * 2 * a.c19) / volume
      r21[i] += (0.18 * (1 - w19) * 2 * a.c21) / volume
      il[i] += (0.044 * (a.low + a.high + 0.14 * a.mrc)) / volume
    }
  }
  evolve(dt, scale, dilution = 1) {
    const h = H * scale,
      hyd = this.hyd,
      { mu, diff, source } = this.cfg
    const { c, sources, bound, work } = this
    for (let k = 0; k < c.length; k++) {
      const D = (diff * diffusivity[k]) / mu
      const sub = Math.max(1, Math.ceil((dt * ((6 * D) / (h * h) + this.peak / h + 0.04)) / 0.9))
      const step = dt / sub,
        a = c[k],
        s = sources[k]
      for (let i = 0; i < sub; i++) {
        transport(g, hyd, a, work, D, step, h)
        for (const j of g.active) {
          let v = a[j] * (i === 0 ? dilution : 1)
          const ackr = (k === 1 || k === 2) && g.region[j] === 1 ? 0.024 : 0
          const consume = this.uptake
            ? 0.0048 + ackr + this.uptake[k][j]
            : 0.0048 +
              ackr +
              (k === 0 ? this.b[j] * 0.00058 : k === 3 ? this.t[j] * 0.00072 : this.t[j] * 0.00045)
          if (k === 2) {
            // Closed reversible exchange before degradation: CCL21 and stromal heparan-sulfate proxy.
            const b = bound[j] * (i === 0 ? dilution : 1)
            const flux = clamp((0.000093 * v * Math.max(0, 60 - b) - 0.00012 * b) * step, -b, v)
            bound[j] = (b + flux) / (1 + 0.0008 * step)
            v -= flux
          }
          a[j] = (v + step * source * s[j]) / (1 + step * consume)
        }
      }
    }
    const [x, t, q] = c
    for (let a = 0; a < 3; a++) {
      const d = shifts[a],
        gc = this.gradient[a],
        gt = this.gradient[a + 3]
      for (const i of g.active) {
        const j = g.mask[i + d] ? i + d : i,
          k = g.mask[i - d] ? i - d : i
        const factor = (i === j || i === k ? 1 : 0.5) / h
        gc[i] = (factor * (x[j] - x[k])) / (0.6 + x[i])
        gt[i] =
          (factor * (t[j] + q[j] + bound[j] * 0.26 - t[k] - q[k] - bound[k] * 0.26)) /
          (0.6 + t[i] + q[i] + bound[i] * 0.26)
      }
    }
  }
  tracerStep(dt, scale) {
    const { rng: r, cfg, hyd } = this
    for (const a of this.traces) {
      const sig = Math.sqrt((2 * dt * diffusivity[a.idx] * cfg.diff) / cfg.mu)
      const p = a.p
      const x = p[0] + (g.sample(hyd.v[0], ...p) * dt + r.norm() * sig) / scale,
        y = p[1] + (g.sample(hyd.v[1], ...p) * dt + r.norm() * sig) / scale,
        z = p[2] + (g.sample(hyd.v[2], ...p) * dt + r.norm() * sig) / scale
      const i = g.at(...p)
      if (
        hyd.net[i] < 0 &&
        (g.port[i] === -1 || g.blood[i] > 0) &&
        r.next() < (-hyd.net[i] * dt) / (H * scale)
      ) {
        a.p = g.pos[r.pick(g.inlets)].slice()
      } else if (radius2(x, y, z) < 1) {
        p[0] = x
        p[1] = y
        p[2] = z
      }
    }
  }
}
