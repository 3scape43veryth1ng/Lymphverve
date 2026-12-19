import { Fluid } from '../organ/fluid.js'
import { grid8 as g, M, H, clamp } from '../organ/anatomy.js'
import { shifts, transport } from '../mouse/flow.js'
export const field = () => new Float64Array(M)
export function exchange(free, bound, [on, off, capacity], dt) {
  return clamp(dt * (on * free * Math.max(0, capacity - bound) - off * bound), -bound, free)
}
export class CoupledFluid extends Fluid {
  constructor(cfg, registry) {
    super(cfg)
    this.uptake = this.c.map(field)
    this.lymph = field().fill(1)
    this.wall = field().fill(1)
    this.map = new Map()
    this.mobile = registry.fields.map((s, k) => {
      const m = {
        ...s,
        c: this.c[k] ?? field(),
        q: this.sources[k] ?? field(),
        uptake: this.uptake[k] ?? field(),
        bound: k === 2 ? this.bound : s.matrix ? field() : null,
        gradient: [field(), field(), field()],
        needsGrad: registry.channels.some((c) => c.ligand === s.id && c.taxis),
        active: false,
      }
      this.map.set(s.id, m)
      return m
    })
    this.extra = this.mobile.slice(4)
    this.conversions = this.extra
      .filter((m) => m.precursor)
      .map((m) => [this.map.get(m.precursor), m])
    for (const ch of registry.channels) ch.field = this.map.get(ch.ligand)
    this.clock = 0
  }
  modifyPermeability() {
    for (const i of g.active) this.K[i] *= this.lymph[i] * this.wall[i]
  }
  evolve(dt, scale, dilution = 1) {
    super.evolve(dt, scale, dilution)
    const h = H * scale,
      hyd = this.hyd
    for (const m of this.extra) {
      if (!m.active) continue
      const D = (m.D * this.cfg.diff) / this.cfg.mu
      const N = Math.max(1, Math.ceil((dt * ((6 * D) / (h * h) + this.peak / h)) / 0.88))
      const step = dt / N,
        c = m.c
      for (let n = 0; n < N; n++) {
        transport(g, hyd, c, this.work, D, step, h)
        const dil = n === 0 ? dilution : 1
        for (const i of g.active) {
          let v = c[i] * dil
          if (m.matrix) {
            const b = m.bound[i] * dil
            const z = exchange(v, b, m.matrix, step)
            v -= z
            m.bound[i] = b + z
          }
          // Robin exchange with a perfused reservoir is separate from cell secretion.
          const blood = m.exchange ? m.exchange * g.blood[i] : 0
          const inlet =
            m.inlet && g.port[i] === 1 && this.clock < this.cfg.pulseSeconds
              ? (m.inlet * this.cfg.antigen * Math.max(0, hyd.net[i])) / h
              : 0
          c[i] =
            (v + step * (this.cfg.source * m.q[i] + inlet + (m.plasma ?? 0) * blood)) /
            (1 + step * (m.decay + m.uptake[i] + blood))
        }
      }
    }
    for (const [a, b] of this.conversions) {
      const rate = -Math.expm1(-dt * b.conversion)
      for (const i of g.active) {
        const x = a.c[i] * rate
        a.c[i] -= x
        b.c[i] += x
      }
    }
    for (const m of this.extra)
      if (m.active && m.needsGrad) {
        for (let axis = 0; axis < 3; axis++) {
          const d = shifts[axis],
            c = m.c,
            out = m.gradient[axis]
          for (const i of g.active) {
            const j = g.mask[i + d] ? i + d : i,
              k = g.mask[i - d] ? i - d : i
            out[i] = ((c[j] - c[k]) * (i === j || i === k ? 1 : 0.5)) / h
          }
        }
      }
  }
}
