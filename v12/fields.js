import { grid8 as g, clamp, distance3, deform } from '../organ/anatomy.js'
import { Fluid } from '../organ/fluid.js'
import { volumeStep } from '../v11/traffic.js'
import { s } from './initial.js'
const sat = (x, k) => x / (x + k)
const scaleRate = (x, t) => 1 - Math.exp(-x / t)
const pos = ([x, y, z]) => ({ x, y, z })
const gateTargets = g.entry.map((line) => pos(line.p.at(-1)))
const inlet = pos(deform(-0.97, 0, 0))

// Local reduced fields sharing the v11 vascular geometry and pressure solver.
// No initial placement information enters these functions.
export class Niche {
  constructor(m) {
    this.fluid = new Fluid(m.cfg)
    this.lymph = 1
    this.vegf = this.ifng = this.anti = this.swell = this.antigen = this.presentation = 0
    this.tension = 0.065
    this.fluid.modifyPermeability = () => {
      for (const i of g.med) this.fluid.K[i] *= this.lymph ** 2
    }
    this.lanes = gateTargets.map(() => [])
    this.sinus = []
    const dc = m.static.filter((a) => a.t === 2)
    const mac = m.static.filter((a) => a.t === 3)
    for (const a of m.nodes) {
      a.neighborhood = []
      a.IL7 = 0.5
      a.BAFF = 0.5
    }
    for (const p of m.slots) {
      const d = (a) => distance3(a, p) * s
      p.links = []
      p.dc = dc.some((a) => d(a) < 11)
      p.mac = mac.some((a) => d(a) < 12)
      p.inlet = Math.exp(-d(inlet) / 51)
      let best = 1e6,
        gate = 0
      for (const [i, a] of gateTargets.entries())
        if (d(a) < best) {
          best = d(a)
          gate = i
        }
      if (g.hevDist[p.i] < 34 && !g.exit[p.i]) this.lanes[gate].push(p.id)
      p.wall = g.sDist[p.i] * s
      if (p.wall < 16) this.sinus.push(p)
      for (const a of m.nodes) {
        const dist = d(a)
        if (dist < 41) {
          // Effective diffusion lengths in material space. Update advection after pressure solves.
          const link = { a, p, w: Math.exp(-0.5 * (dist / 16) ** 2), forward: 1 }
          p.links.push(link)
          a.neighborhood.push(link)
        }
      }
      if (!p.links.length) {
        const a = m.nodes.reduce((u, v) => (d(u) < d(v) ? u : v))
        const link = { a, p, w: Math.exp(-0.5 * (d(a) / 16) ** 2), forward: 1 }
        p.links.push(link)
        a.neighborhood.push(link)
      }
    }
    this.solve(m)
    this.fields(m, 0)
  }
  solve(m) {
    const f = this.fluid
    f.n.fill(0)
    f.f.fill(0)
    for (const p of m.slots) if (m.occ[p.id]) f.n[p.i]++
    for (const a of m.static) {
      f.n[a.i]++
      if (a.t === 4) f.f[a.i] = 1 + this.tension
    }
    f.solve(s * Math.cbrt(m.volume), 1)
    const [u, v, w] = f.hyd.v
    for (const a of m.nodes)
      for (const link of a.neighborhood) {
        const { p } = link,
          i = a.i
        const adv = (p.x - a.x) * u[i] + (p.y - a.y) * v[i] + (p.z - a.z) * w[i]
        link.forward = Math.exp(clamp((s * adv) / 36, -1, 1))
      }
    this.capture = f.hyd.outflux / (500 + f.hyd.outflux)
  }
  fields(m, minutes) {
    // Afferent input is a soluble model tracer. Retention and presentation have separate lags.
    const t = m.minute / 60,
      pulse = t > m.cfg.start && t <= m.cfg.start + m.cfg.duration ? m.cfg.dose : 0
    this.antigen += scaleRate(minutes, 120) * (pulse - this.antigen)
    this.presentation += scaleRate(minutes, 480) * (this.antigen - this.presentation)
    let activeT = 0,
      activeB = 0,
      totalT = 0,
      helper = 0,
      pressure = 0
    for (const a of m.nodes) {
      let T = 0,
        B = 0,
        help = 0
      for (const { p, w } of a.neighborhood) {
        const c = m.occ[p.id]
        if (!c) continue
        if (c.t) B += w
        else {
          T += w
          help += c.act * w
        }
      }
      const lt = (B + 0.5) / (B + T + 1)
      // Local LT/TNF maintenance and turnover. The signals can reverse at every node.
      const gate = 1 / (1 + Math.exp(-15 * (lt - 0.535)))
      a.fdc += scaleRate(minutes, gate > a.fdc ? 210 : 390) * (gate - a.fdc)
      a.high = (1 - a.fdc) * (1 - lt)
      a.help = help / (T + 1)
      a.IL7 = (m.cfg.il7 * (0.12 + 0.88 * (1 - a.fdc))) / (1 + T / 95)
      a.BAFF = (m.cfg.baff * (0.18 + 0.82 * a.fdc)) / (1 + B / 88)
      pressure += (T + B) / (a.neighborhood.reduce((n, k) => n + k.w, 0) || 1)
    }
    for (const p of m.slots) {
      let norm = 0,
        x = 0,
        c = 0,
        il = 0,
        ba = 0,
        h = 0
      for (const k of p.links) {
        const w = k.w * k.forward,
          a = k.a
        norm += w
        x += w * a.fdc
        c += w * (0.4 * (1 - a.fdc) + 0.6 * a.high)
        il += w * a.IL7
        ba += w * a.BAFF
        h += w * a.help
      }
      p.x5 = x / norm
      p.r7 = c / norm
      p.il7 = sat(il / norm, 0.23)
      p.baff = sat(ba / norm + (p.mac ? 0.1 * m.cfg.baff : 0), 0.24)
      p.help = sat(h / norm, 0.013)
      const a = m.occ[p.id]
      if (a) {
        if (a.t) activeB += a.act
        else {
          totalT++
          activeT += a.act
          helper += a.eff
        }
      }
    }
    const stim = sat(activeT + activeB, 48)
    const veg = m.cfg.vegf * (0.5 * this.antigen + 0.42 * sat(activeB, 35) + 0.36 * stim)
    this.vegf += scaleRate(minutes, 360) * (veg - this.vegf)
    this.ifng +=
      scaleRate(minutes, 600) *
      (m.cfg.ifng * (0.04 * sat(totalT, 1800) + sat(helper, 35)) - this.ifng)
    // Optional cross-tissue hypotheses default to zero, separate from mouse LN IFN-gamma.
    this.anti = this.ifng + (m.cfg.th2 + m.cfg.th17) * sat(activeT, 40)
    const added = Math.max(0, this.lymph - 1)
    this.growth =
      (m.cfg.vegf * 0.0015) / (1 + 1.5 * this.anti) + (0.036 * this.vegf) / (1 + 1.5 * this.anti)
    this.regression =
      (0.0011 + 0.015 * this.anti) * this.lymph + (0.005 + 0.016 * this.anti) * added
    this.lymph += (minutes / 60) * (this.growth - this.regression)
    this.swell += scaleRate(minutes, 180) * (0.6 * stim + 0.4 * this.antigen - this.swell)
    // Effective sinus perimeter reaches adjacent sites during vessel remodeling.
    for (const p of this.sinus) {
      const depth = (6.6 + 6 * (this.lymph - 1) - p.wall) / 2.6
      p.access = clamp(depth)
    }
    const strain = Math.cbrt(m.volume) - 1
    let tension = 0
    for (const e of m.edges) {
      const a = m.nodes[e.i],
        b = m.nodes[e.j]
      const length = distance3(a, b) * s * (1 + strain)
      const stress = length / e.rest - 1
      e.rest += scaleRate(minutes, 360) * (length - e.rest)
      tension += Math.max(0, 0.065 * (1 - 0.53 * this.swell) + stress)
    }
    this.tension = tension / m.edges.length
    this.occupancy = pressure / m.nodes.length
  }
  step(m) {
    if (m.minute % 5 === 0) this.fields(m, 5)
    const packing = m.packed / (m.material * m.volume)
    m.volume = volumeStep(m.volume, packing, this.tension, 60)
    if (m.minute % 60 === 0) this.solve(m)
  }
}
