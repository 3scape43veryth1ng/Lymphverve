import { Model } from '../naive/model.js'
import { d2 } from '../naive/tissue.js'
import { profile } from '../follicle/stroma.js'
import visium from './spatial.json' with { type: 'json' }
export const conditions = {
  short: ['Narrow neighborhood', { competition: 3, spread: 28.5 }],
  long: ['Wide neighborhood', { competition: 3, spread: 47.5 }],
  larger: ['Spatial contrast · scale ×1.2', { competition: 3, size: 1.2 }],
  bigV5: ['Legacy model · scale ×1.2', { legacy: true, size: 1.2 }],
  light: ['Medium spatial contrast', { competition: 1.5 }],
  noLT: ['Disable stromal LT/TNF response', { competition: 3, feedback: 0 }],
  noCX: ['Disable B cell CXCR5 response', { competition: 3, cxcr5: 0 }],
  noCC: ['Disable CCR7 migration', { competition: 3, noCC: true }],
  plain: ['Remove spatial weights', { competition: 3, plain: true }],

  trc: ['Stromal memory', { memory: 1 }],
  remain: ['Stromal memory + contrast', { competition: 1.5, memory: 1 }],
  retain: ['Stromal memory + high contrast', { competition: 2.5, memory: 1 }],
  lock: ['Strong memory + contrast', { competition: 1.5, memory: 2 }],
  v5: ['Legacy model', { legacy: true }],
  freeze: ['Freeze stroma after 4 h', { legacy: true, freeze: true }],
  off: ['Remove LT and TNF after 4 h', { legacy: true, off: true }],
  blind: ['Disable B cell CXCR5 after 4 h', { legacy: true, blind: true }],

  sharp: ['Spatial contrast 2', { competition: 2 }],
  strong: ['Spatial contrast 3', { competition: 3 }],
  mix: ['Spatial contrast + locality', { competition: 2, sigma: 15 }],
  brake: ['Regional feedback 1', { competition: 1.5, brake: 1 }],
  brake2: ['Regional feedback 2', { competition: 1.5, brake: 2 }],

  local: ['Local presentation', {}],
  wide: ['Regional competition', { competition: 1 }],
  half: ['Weak competition', { competition: 0.5 }],
  more: ['Strong competition', { competition: 1.5 }],
  cap: ['Stromal competition', { limit: 1 }],
  cap2: ['Strong stromal competition', { limit: 1.5 }],
}
const w19 = visium.weights.Ccl19
const val = (a, i) =>
  a.high * profile[0][i] + a.low * profile[1][i] + a.mrc * profile[2][i] + a.fdc * profile[3][i]
function kernel(p, nodes, sigma) {
  const z = []
  let total = 0
  for (const a of nodes) {
    const d = d2(p, a)
    if (d > 9 * sigma * sigma) continue
    const mass = Math.exp(-d / (2 * sigma * sigma))
    total += mass
    z.push([a, mass])
  }
  if (!z.length) return [[p.soma, 1]]
  for (const e of z) e[1] /= total
  return z
}
export class Boundary extends Model {
  constructor(opts = {}) {
    super({
      normal: true,
      depth: 8,
      pulse: 0,
      sigma: 12,
      spread: 38,
      competition: 0,
      limit: 0,
      ebiRest: 0.32,
      ...opts,
    })
    if (this.cfg.pulse !== 0) throw Error('Boundary assay is antigen-free')
    if (this.cfg.legacy) return
    for (const p of this.sites) p.sources = kernel(p, this.frc, this.cfg.sigma)
    for (const a of this.frc) a.regional = kernel(a, this.frc, this.cfg.spread)
    this.ready = true
    this.stroma(false)
    this.fieldUpdate()
    this.history[0] = this.metrics()
  }
  add(i, type) {
    const c = super.add(i, type)
    if (!this.cfg.legacy && type === 1) c.ebi = this.cfg.ebiRest
    if (this.cfg.noCC) c.c7 = 0
    return c
  }
  stroma(update = true) {
    if (this.cfg.legacy) {
      if (this.time === 240 && this.cfg.off) this.cfg.feedback = 0
      if (this.time === 240 && this.cfg.blind) {
        this.cfg.cxcr5 = 0
        for (const c of this.immune) if (c.type === 1) c.x5 = 0
      }
      return super.stroma(update && !(this.time >= 240 && this.cfg.freeze))
    }

    if (update && this.ready && this.cfg.memory)
      for (const a of this.frc) {
        // Integrate sustained TRC identity. Dampen subsequent LT responses locally.
        a.persist = (a.persist || 0) * 0.99 + 0.01 * a.high
        a.lt *= Math.exp(-0.11 * this.cfg.memory * 3 * a.persist ** 2)
      }
    if (update && this.ready && this.cfg.brake)
      for (const a of this.frc) {
        // A nonlocal inhibitory feedback on LT-dependent fate, test only.
        a.lt *= Math.exp(-0.11 * this.cfg.brake * Math.max(0, a.range - 0.28))
      }
    super.stroma(update)
    if (!this.ready) return
    const { competition, limit } = this.cfg
    const weight = this.cfg.reference?.w19 ?? (this.cfg.plain ? 0.45 : w19)
    for (const a of this.frc) {
      const strengths = this.cfg.reference?.ligands
      if (strengths) {
        const activity = (v) => v[0] * a.high + v[1] * a.low + v[2] * a.mrc + v[3] * a.fdc
        a.cx = activity(strengths.Cxcl13)
        a.cc = weight * activity(strengths.Ccl19) + (1 - weight) * activity(strengths.Ccl21a)
      } else a.cc = weight * val(a, 2) + (1 - weight) * val(a, 1)
    }
    for (const a of this.frc) {
      let r = 0,
        s = 0
      for (const [b, w] of a.regional) {
        r += b.cx * w
        s += b.cc * w
      }
      a.range = r
      a.X = a.cx - competition * r
      a.Y = a.cc - competition * s
      if (limit) {
        a.X = a.cx * Math.exp(-limit * 3 * Math.max(0, r - 0.37))
      }
    }
  }
  fieldUpdate() {
    if (!this.ready) return super.fieldUpdate()
    const [X, Y, I, B, O, A] = this.fields
    const M = (this.motionField ??= new Float64Array(X.length))
    const N = (this.motionCC ??= new Float64Array(X.length))
    for (const p of this.sites) {
      let x = 0,
        y = 0,
        u = 0,
        i = 0,
        b = 0,
        o = 0,
        m = 0,
        a = 0
      const list = p.sources
      for (let j = 0; j < list.length; j++) {
        const q = list[j][0],
          w = list[j][1]
        x += w * (this.cfg.competition ? q.cx : q.X)
        y += w * q.Y
        u += w * q.cc
        m += w * q.X
        i += w * q.il
        b += w * q.ba
        o += w * q.ox
        a += w * q.antigen
      }
      const k = p.id
      X[k] = x
      Y[k] = u
      N[k] = y
      I[k] = i
      B[k] = b
      O[k] = o
      M[k] = m
      A[k] = a
    }
  }
  move() {
    if (!this.cfg.competition) return super.move()
    // Movement potentials may be signed. Never feed them into ligand or fate updates.
    const [x, y] = this.fields
    this.fields[0] = this.motionField
    this.fields[1] = this.motionCC
    try {
      super.move()
    } finally {
      this.fields[0] = x
      this.fields[1] = y
    }
  }
}
