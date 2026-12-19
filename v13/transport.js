import { grid8 as g, M, H } from '../organ/anatomy.js'
import { shifts } from '../mouse/flow.js'
import { s } from '../v12/initial.js'
const buf = () => new Float64Array(M)
const active = Int32Array.from([...g.active].sort((a, b) => a - b))
// Each tridiagonal block represents an implicit finite-volume face balance.
// Factoring only when hydraulics change avoids a CFL-sized step for every field.
export class Axis {
  constructor(hyd, h, D, dt, axis) {
    const l = (this.lower = buf()),
      u = (this.upper = buf()),
      inv = (this.inv = buf())
    this.di = shifts[axis]
    inv.fill(1)
    for (let k = 0; k < g.L; k++)
      if (g.axes[k] === axis) {
        const i = g.i[k],
          j = g.j[k],
          v = hyd.u[k]
        const f = (dt / h) * (D / h + Math.max(0, v))
        const b = (dt / h) * (D / h + Math.max(0, -v))
        inv[i] += f
        inv[j] += b
        l[j] = f
        u[i] = b
      }
    for (let k = 0; k < active.length; k++) {
      const i = active[k]
      inv[i] = 1 / (inv[i] - l[i] * u[i - this.di])
      u[i] *= inv[i]
    }
  }
  apply(c) {
    const { lower: l, upper: u, inv, di } = this
    for (let k = 0; k < active.length; k++) {
      const i = active[k]
      c[i] = (c[i] + l[i] * c[i - di]) * inv[i]
    }
    for (let k = active.length - 1; k >= 0; k--) {
      const i = active[k]
      c[i] += u[i] * c[i + di]
    }
  }
}
// Effective porous diffusivity (µm²/s), local loss time (s), and receptor scale.
// The Laplacian is the ensemble Brownian limit. No second random displacement is added.
export const species = {
  CXCL13: [1.25, 240, 0.034],
  CCL21: [0.72, 300, 0.035],
  IL7: [2.8, 180, 0.052],
  BAFF: [2, 210, 0.036],
  oxysterol: [1.1, 175, 0.022],
  antigen: [5, 1500, 0.013],
}
export class Solutes {
  constructor(m, opts, lib) {
    this.lib = lib
    this.dt = opts.stepSeconds
    this.advection = opts.advection
    this.diffusion = opts.diffusion
    this.volume = m.volume
    this.names = Object.keys(species)
    this.c = this.names.map(buf)
    this.source = this.names.map(buf)
    this.maxResidual = 0
    this.firstMass = 0
    this.effluent = 0
    this.build(m)
    this.deposit(m)
    // Initial steady-state approximation for stromal products, no initial pulse.
    for (let i = 0; i < 1200 / this.dt; i++) this.advance(m)
  }
  build(m) {
    const h = H * s * Math.cbrt(m.volume),
      dt = this.dt
    const { u, net } = m.env.fluid.hyd
    const flow = { u: u.map((x) => x * this.advection) }
    this.ops = this.names.map((k) => {
      const [D, tau] = species[k],
        factor = buf()
      for (const i of active)
        factor[i] = Math.exp(-dt * (1 / tau + (Math.max(0, -net[i]) * this.advection) / h))
      return {
        factor,
        axes: [0, 1, 2].map((d) => new Axis(flow, h, (D * this.diffusion) / m.cfg.mu, dt, d)),
      }
    })
  }
  deposit(m) {
    for (const q of this.source) q.fill(0)
    const [x, y, il, ba, ox, ag] = this.source
    const st = this.lib.stroma
    for (const a of m.nodes) {
      const at = a.i,
        f = a.fdc
      const b = st.FDC,
        t = st['Ccl19hi TRC']
      const mix = (k) => f * b[k] + (1 - f) * t[k]
      x[at] += f * (0.6 + (0.4 * mix('Cxcl13')) / b.Cxcl13)
      y[at] += (1 - f) * (0.6 + (0.4 * mix('Ccl21a')) / t.Ccl21a)
      il[at] += a.IL7 * (0.5 + (0.5 * mix('Il7')) / t.Il7)
      ba[at] += a.BAFF * (0.5 + (0.5 * mix('Tnfsf13b')) / b.Tnfsf13b)
      ox[at] += a.rim * (0.1 + 3 * f * (1 - f)) * (0.5 + (0.5 * mix('Ch25h')) / st.MRC.Ch25h)
    }
    for (const a of m.static) if (a.t === 3) ba[a.i] += 0.22 * m.cfg.baff
    for (const i of g.inlets) ag[i] += m.env.antigen * 35
  }
  advance(m) {
    const old = this.volume
    this.volume = m.volume
    const dilute = old / this.volume
    let mass = 0,
      delta = 0
    for (let k = 0; k < this.names.length; k++) {
      const { factor, axes } = this.ops[k],
        c = this.c[k],
        source = this.source[k]
      const dt = this.dt,
        supply = dt / (240 * m.volume)
      let sum = 0,
        end = 0
      for (let j = 0; j < active.length; j++) {
        const i = active[j]
        c[i] = c[i] * dilute * factor[i] + source[i] * supply
        sum += c[i]
      }
      for (let d = 0; d < 3; d++) axes[d].apply(c)
      for (let j = 0; j < active.length; j++) end += c[active[j]]
      mass += sum
      delta += Math.abs(end - sum)
    }
    this.maxResidual = Math.max(this.maxResidual, delta / Math.max(1e-12, mass))
    if (!Number.isFinite(mass) || this.maxResidual > 1e-8) throw Error('Solute face balance')
  }
  connect(m) {
    const [x, y, il, ba, ox, ag] = this.c
    for (const p of m.slots) {
      const i = p.i
      // Fast contact-bound component and a transported soluble component.
      p.x5 = 0.62 * p.boundX + (0.38 * x[i]) / (0.034 + x[i])
      p.r7 = 0.62 * p.boundY + (0.38 * y[i]) / (0.035 + y[i])
      p.il7 = 0.65 * p.boundIL + (0.35 * il[i]) / (0.052 + il[i])
      p.baff = 0.65 * p.boundBA + (0.35 * ba[i]) / (0.036 + ba[i])
      p.ox = ox[i] / (0.022 + ox[i])
      p.ag = ag[i] / (0.013 + ag[i])
    }
  }
  captureLocal(m) {
    for (const p of m.slots) {
      p.boundX = p.x5
      p.boundY = p.r7
      p.boundIL = p.il7
      p.boundBA = p.baff
    }
  }
  step(m) {
    if (m.minute % 60 === 0) this.build(m)
    if (m.minute % 5 === 0) {
      this.captureLocal(m)
      this.deposit(m)
    }
    for (let i = 0; i < 60 / this.dt; i++) this.advance(m)
    this.connect(m)
  }
}
