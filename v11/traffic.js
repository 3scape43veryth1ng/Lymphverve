// Open lymphocyte boundaries. Rates below are hypotheses for the reduced mouse geometry.
// See HOMEOSTASIS.md for empirical constraints, units and the calibration protocol.
import { grid8 as g, radius2, inner } from '../organ/anatomy.js'
import { cell } from '../organ/seed.js'
import { Random } from '../mouse/simulation.js'

const sat = (v, k) => (v > 0 ? v / (v + k) : 0)
const area = g.entry.map(
  ({ p, r }) =>
    2 *
    Math.PI *
    r *
    p.slice(1).reduce((sum, b, i) => sum + Math.hypot(...b.map((v, j) => v - p[i][j])), 0),
)
const total = area.reduce((a, b) => a + b)
const arrival = (r) => {
  let x = r.next() * total
  for (let i = 0; i < area.length; i++) if ((x -= area[i]) <= 0) return i
  return area.length - 1
}
export const cellVolume = (a) => (4 * Math.PI * a.rad ** 3) / 3
export const volumeStep = (volume, fraction, tension, seconds) => {
  // Relaxation of log-volume under packing pressure, FRC traction and capsule elasticity.
  const strain = Math.log(volume)
  const drive = fraction / 0.4 - 1 - 1.6 * (tension - 0.065) - 1.05 * strain
  return Math.exp(strain + (seconds * drive) / 300)
}
export const arrest = (t, c21, c12, cfg) => {
  const r7 = (cfg.sensitivity?.Ccr7 ?? 1) * (1 - (cfg.block?.R7 ?? 0))
  const r4 = cfg.sensitivity?.Cxcr4 ?? 1
  const chem = sat(c21 * r7 * (t === 0 ? 1 : 0.45) + c12 * r4 * (t === 0 ? 0.35 : 0.9), 0.16)
  return (cfg.pnad ?? 1) * 0.85 * chem
}
export const recovery = (seconds) => -Math.expm1(-seconds / 2700)
export function passageRate(t, s1p, r7, activation, age) {
  const competent = recovery(age) / (1 + 4 * activation)
  return ((t === 0 ? 0.00094 : 0.00068) * competent * sat(s1p, 0.15)) / (1 + 1.25 * r7)
}
export const capture = (q) => sat(q, 500)

export class Recirculation {
  constructor(sim) {
    const { cfg } = sim
    for (const key of ['pnad', 'bloodB'])
      if (cfg[key] != null && !(Number.isFinite(cfg[key]) && cfg[key] >= 0 && cfg[key] <= 1))
        throw Error('Invalid ' + key)
    this.seed = cfg.trafficSeed ?? cfg.seed
    this.queue = []
    this.packed = sim.cells.reduce((v, a) => v + cellVolume(a), 0)
    this.material = sim.initial.volume
    this.fraction = this.packed / this.material
    this.flowGate = 0
    this.log = {
      offered: 0,
      arrested: 0,
      overflow: 0,
      expired: 0,
      retries: 0,
      returned: 0,
      enteredT: 0,
      enteredB: 0,
      exitedT: 0,
      exitedB: 0,
      sinusProbes: 0,
      waitSeconds: 0,
      exposureT: 0,
      exposureB: 0,
      personT: 0,
      personB: 0,
    }
  }
  scale(sim) {
    this.fraction = this.packed / (this.material * sim.vol)
    return (
      sim.unit *
      Math.cbrt(volumeStep(sim.vol, this.fraction, sim.tension, sim.dt * sim.cfg.elastic))
    )
  }
  rollback(a, sim) {
    const l = this.log
    l[a.t ? 'enteredB' : 'enteredT']--
    l.waitSeconds -= sim.time - a.queuedAt
    l.returned++
    this.packed -= cellVolume(a)
  }
  egress(sim) {
    const { dt, cfg, time, cells } = sim,
      l = this.log
    this.flowGate = capture(sim.fluid.hyd.outflux / sim.packet ** 2)
    let keep = 0
    for (const a of cells) {
      if (a.t < 2) {
        if (a.t) l.personB += dt
        else l.personT += dt
        if (g.exit[a.i]) {
          if (a.t) l.exposureB += dt
          else l.exposureT += dt
          // Initial residents have regained S1PR1. Only HEV arrivals have a known elapsed time.
          const rate = passageRate(
            a.t,
            a.state.Egress || 0,
            a.r7,
            a.state.activation,
            a.birth ? time - a.birth : Infinity,
          )
          const r = new Random(this.seed ^ Math.imul(a.uid, 0x9e3779b1) ^ Math.imul(time, 327373))
          if (r.next() < -Math.expm1(-dt * cfg.traffic * cfg.exit * rate)) {
            l.sinusProbes++
            if (r.next() < this.flowGate) {
              sim.exit++
              if (a.t) l.exitedB++
              else l.exitedT++
              this.packed -= cellVolume(a)
              continue
            }
          }
        }
      }
      cells[keep++] = a
    }
    cells.length = keep
  }
  recruit(sim) {
    const { cfg, time, dt, fluid } = sim,
      l = this.log
    // Candidate flux per effective HEV wall area per hour. Independent of the tissue cell count.
    const factor = (sim.scale / sim.packet) ** 2
    const rate = (0.16 * total * factor * cfg.traffic * cfg.entry) / 3600
    const r = new Random(this.seed ^ Math.imul(time, 262147) ^ 0x2148d)
    let offset = 0
    while ((offset -= Math.log1p(-r.next())) < rate * dt) {
      l.offered++
      const gate = arrival(r),
        t = +(r.next() < (cfg.bloodB ?? 0.36)),
        p = r.pick(g.entry[gate].p)
      const i = g.at(...p)
      if (r.next() >= arrest(t, fluid.map.get('CCL21').c[i], fluid.map.get('CXCL12').c[i], cfg))
        continue
      l.arrested++
      if (
        this.queue.filter((a) => a.gate === gate).length >= Math.ceil((area[gate] * factor) / 50)
      ) {
        l.overflow++
        continue
      }
      this.queue.push({
        gate,
        t,
        at: time,
        next: time + 30 + 120 * r.next(),
        rng: new Random(this.seed ^ Math.imul(l.offered, 0x16135)),
      })
    }
  }
  cross(sim, q) {
    const { cfg, time } = sim,
      { gate, t, rng: r } = q,
      line = g.entry[gate],
      scale = sim.scale / sim.packet
    for (let j = 0; j < 12; j++) {
      const p = r.pick(line.p),
        u = r.norm(),
        v = r.norm(),
        w = r.norm()
      const d = (line.r + (4.2 + r.next() * 5) / scale) / (Math.hypot(u, v, w) || 1)
      const x = p[0] + u * d,
        y = p[1] + v * d,
        z = p[2] + w * d,
        i = g.at(x, y, z)
      if (radius2(x, y, z) > inner ** 2 || g.insideVessel(x, y, z, i, 2.25 / scale) || g.exit[i])
        continue
      const limit = (6.3 / scale) ** 2
      if (sim.cells.some((a) => (a.x - x) ** 2 + (a.y - y) ** 2 + (a.z - z) ** 2 < limit)) continue
      const a = cell(
        cfg.sizeSeed ?? cfg.seed,
        sim.nextID++,
        t,
        { x, y, z },
        'HEV entry',
        gate,
        cfg.motionSeed ?? cfg.seed,
      )
      a.birth = time
      a.queuedAt = q.at
      a.prevX = x
      a.prevY = y
      a.prevZ = z
      this.log[t ? 'enteredB' : 'enteredT']++
      this.log.waitSeconds += time - q.at
      sim.entry++
      sim.cells.push(a)
      this.packed += cellVolume(a)
      return true
    }
    return false
  }
  step(sim) {
    this.egress(sim)
    this.recruit(sim)
    this.queue = this.queue.filter((q) => {
      if (sim.time - q.at >= 480) {
        this.log.expired++
        return false
      }
      if (sim.time < q.next) return true
      if (this.cross(sim, q)) return false
      this.log.retries++
      q.next = sim.time + 20
      return true
    })
  }
  metrics() {
    return {
      ...this.log,
      waiting: this.queue.length,
      flowCapture: this.flowGate,
      packing: this.fraction,
    }
  }
}
