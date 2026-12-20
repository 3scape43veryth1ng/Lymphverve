// Open-system hypotheses. Lengths in mm, time in min, blood counts per microlitre.
// Only the initial conditions come from the Visium section.
import { SignalInputs } from '../v18/signals.js'
import summary from './fields.json' with { type: 'json' }
import { random, s } from '../v14/model.js'
export { summary }
const sat = (x, k) => x / (k + x)
const vec = () => new Float64Array(summary.fields.fdc.length)
const mean = (a) => a.reduce((x, y) => x + y, 0) / a.length
const fraction = [0.09, 0.73, 0.16] // Independent medians. Leave the remainder unassigned.
export function vesselGeometry(domain) {
  const paths = domain.lines.filter((l) => l.kind === 'HEV')
  let length = 0
  for (const { p } of paths)
    for (let j = 1; j < p.length; j++)
      length += Math.hypot(...p[j].map((x, k) => x - p[j - 1][k])) / 1000
  return { length, paths: paths.length }
}
export class Physiology {
  constructor(m, opts) {
    if (!m.free || !m.traffic || m.traffic.legacyEntry)
      throw Error('Requires released 3D tissue and staged HEV exchange')
    this.rng = random(m.seed ^ 0x41ac86)
    this.selection = random(m.seed ^ 0x6c088)
    this.geometry = vesselGeometry(m.domain)
    this.blood = opts.blood ?? summary.blood.p50
    this.area = opts.area ?? 1
    this.bloodFlow = opts.bloodFlow ?? 1
    this.parallel = opts.parallel ?? 32
    this.radius = opts.radius ?? 0.02
    this.capture = opts.capture ?? 1
    this.packing = opts.packing ?? 1e6
    this.s1pr2 = opts.s1pr2 ?? 1
    this.tfh = opts.tfh ?? 1
    this.depot = opts.depot ?? 0
    this.stromal = opts.stromal ?? true
    for (const k of [
      'blood',
      'area',
      'bloodFlow',
      'parallel',
      'radius',
      'capture',
      'packing',
      's1pr2',
      'tfh',
      'depot',
    ])
      if (!Number.isFinite(this[k]) || this[k] < 0) throw Error('Invalid physiological input ' + k)
    if (!this.packing || this.tfh > 1 || this.s1pr2 > 1 || this.depot > 1)
      throw Error('Invalid maintenance parameters')
    this.weight = (this.packing * m.domain.xy.length * (m.domain.pitch / 1000) ** 3) / m.initial
    this.delivered = [0, 0, 0]
    this.integral = [0, 0, 0]
    this.pools = fraction.map(() => [])
    // Sample one unique record per eligible starting agent. No HEV import of mature GC/Tfh.
    const activated = new Set(m.supply[4])
    for (const h of new Set([...m.supply[1], ...activated])) {
      const state = m.profile(h)?.state ?? m.data.states[m.type[h]]
      if (state === 'GC' || state === 'Tfh' || state === 'Tfr') continue
      const lin = m.g[h] === 0 ? 0 : m.g[h] === 6 ? 2 : 1
      this.pools[lin].push([
        h,
        state === 'Activated' || state === 'Cytotoxic'
          ? 4
          : state === 'Naive' && lin !== 2
            ? lin === 0
              ? 3
              : 2
            : 1,
      ])
    }
    this.x = Object.fromEntries(
      Object.entries(summary.fields).map(([k, v]) => [k, Float64Array.from(v)]),
    )
    if (m.data.direct) this.inputs = new SignalInputs(m.density.length)
    this.store = Float64Array.from(this.x.fdc, (v) => v * this.depot)
    this.tnf = vec()
    this.helperInput = vec()
    this.gradient = [vec(), vec(), vec()]
    this.divisions = 0
    this.gcLoss = 0
    this.gcExit = 0
    this.updateFlow(m)
  }
  updateFlow(m) {
    const { length, paths } = this.geometry
    this.A = 2 * Math.PI * this.radius * length * m.scale * this.parallel * this.area
    this.Q =
      paths *
      this.parallel *
      Math.PI *
      this.radius ** 2 *
      60 *
      this.bloodFlow *
      (m.mesh.perfusion ?? 1)
    this.wall = this.Q > 0 ? -Math.expm1((-this.capture * this.A) / this.Q) : 0
    this.flux = (m.inflow * this.blood * this.Q) / this.weight
    if (!Number.isFinite(this.flux) || this.flux > 1e5 || this.flux < 0)
      throw Error('Unsupported blood delivery rate')
  }
  recruit(m, events) {
    this.updateFlow(m)
    for (let j = 0; j < 3; j++) {
      const pool = this.pools[j],
        rate = this.flux * fraction[j]
      if (!pool.length) continue
      this.integral[j] += rate
      const n = events(rate, this.rng)
      this.delivered[j] += n
      for (let k = 0; k < n; k++) {
        if (this.rng() >= this.wall) continue
        const [parent, route] = pool[Math.floor(this.rng() * pool.length)]
        m.emit(route, parent)
      }
    }
  }
  // State variables are overlapping effective programs, not counts of distinct fibroblasts.
  update(m, i, lt, dc, helper, gc) {
    const q = m.mesh,
      x = this.x,
      vol = m.volumeRatio,
      r = q.released
    let tnf = this.tnf[i],
      co = this.helperInput[i]
    for (const j of m.neighbors[i]) {
      tnf += 0.5 * this.tnf[j]
      co += 0.5 * this.helperInput[j]
    }
    const mech = 1 / (1 + 2 * q.strain[i]),
      b = q.B[i],
      t = q.T[i],
      d = sat(dc, 1)
    const step = (key, goal, tau) => {
      if (this.inputs) goal = this.inputs.goal(key, i, goal)
      x[key][i] += -Math.expm1(-5 / tau) * (goal - x[key][i])
    }
    step('lt', sat(lt, 5 * vol) * (0.65 + 0.35 * sat(tnf, vol)), 300)
    const signal = x.lt[i] * mech
    step('mrc', signal * (0.3 + 0.7 * q.lymph[i]) * (1 - 0.5 * b), 1440)
    step(
      'fdc',
      (signal * b * (x.fdc[i] + 0.65 * x.mrc[i])) / (0.24 + x.fdc[i] + 0.65 * x.mrc[i]),
      960,
    )
    step('trc', signal * t * (0.72 + 0.28 * d), 900)
    step('crc', mech * q.collagen[i] * (0.35 + 0.65 * b), 1440)
    step('pv', mech * (0.55 * q.hev[i] + 0.45 * q.collagen[i]), 1800)
    step('adhesion', mech * (0.5 * x.pv[i] + 0.3 * d + 0.2 * signal), 420)
    step('gcSignal', sat(gc + 0.5 * helper, vol), 180)
    step('help', sat(co + 0.25 * helper, vol), 120)
    step('clearance', 0.5 * x.fdc[i] + 0.25 * x.trc[i] + 0.25 * sat(gc, vol), 480)
    this.store[i] *= Math.exp(-5 * (Math.LN2 / 2880 + 0.0003 * sat(gc, vol)))
    if (!this.stromal) return
    const fdc = x.fdc[i],
      trc = x.trc[i]
    const output = [
      fdc + 0.4 * x.mrc[i],
      trc,
      0.55 * trc + 0.45 * q.lymph[i] * mech,
      x.crc[i],
      (0.55 * fdc + 0.25 * x.mrc[i] + 0.2 * d) / (1 + 0.25 * b),
      trc / (1 + 0.25 * t),
    ]
    const rates = [0.018, 0.016, 0.011, 0.008, 0.017, 0.012]
    for (let j = 0; j < 6; j++) r[j][i] += rates[j] * (output[j] - r[j][i])
  }
  help(m, i) {
    return this.tfh * m.mesh.help[i] * (0.3 + 0.7 * this.x.help[i]) * sat(this.x.fdc[i], 0.2)
  }
  restraint(m, i, state, h) {
    if (state !== 'GC' && state !== 'Tfh') return 0
    return (
      (1 + (this.inputs && h != null ? 0.25 * (m.profile(h)?.confinement ?? 0) : 0)) *
      this.s1pr2 *
      (state === 'GC' ? 1 : 0.55) *
      (0.35 + 0.65 * this.x.gcSignal[i]) *
      sat(m.traffic.tissue[i], 0.08)
    )
  }
  motility(m, i, state, h) {
    if (state !== 'GC' && state !== 'Tfh') return 1
    return 1 / (1 + 2 * this.restraint(m, i, state, h) + 1.5 * this.help(m, i))
  }
  // A finite, optional FDC-bound depot may support local expansion. There is no replacement rule.
  select(m, h, i) {
    const help = this.help(m, i)
    if (this.selection() < -Math.expm1(-0.00065 / (1 + 10 * help))) {
      this.gcLoss++
      m.remove(h, true)
      return false
    }
    if (
      this.store[i] &&
      m.minute - m.birth[h] >= 360 &&
      this.selection() < -Math.expm1(-0.003 * help * sat(this.store[i], 0.12))
    ) {
      this.divide(m, h, i)
    }
    return true
  }
  divide(m, parent, i) {
    const h = m.rows.length
    if (h >= m.alive.length) m.grow(Math.ceil(1.35 * h) + 128)
    m.rows.push(m.uniqueRows ? null : m.rows[parent])
    m.initialize(h, 6, parent)
    m.spot[h] = m.start[h] = i
    m.xy.set(m.xy.subarray(parent * 3, parent * 3 + 3), 3 * h)
    m.origin.set(m.xy.subarray(3 * h, 3 * h + 3), 3 * h)
    m.active++
    m.counts[0]++
    m.density[i]++
    this.divisions++
    if (m.recordEvents)
      m.log.push([
        m.minute,
        h + 1,
        'division',
        'Local GC daughter',
        'B',
        s.barcodes[i],
        m.uniqueRows ? '' : m.rows[h] + 1,
      ])
  }
  report() {
    return {
      A: this.A,
      Q: this.Q,
      wall: this.wall,
      weight: this.weight,
      delivered: this.delivered,
      expected: this.integral,
      divisions: this.divisions,
      gcLoss: this.gcLoss,
      gcExit: this.gcExit,
      store: mean(this.store),
      means: Object.fromEntries(Object.entries(this.x).map(([k, v]) => [k, mean(v)])),
    }
  }
}
