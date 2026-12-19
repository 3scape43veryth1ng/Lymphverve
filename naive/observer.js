// Read-only spatial assay. The simulator never reads these outputs.
import { d2, random, shuffle } from './tissue.js'
import { radius2 } from '../mouse/flow.js'
export class Observer {
  constructor(sim) {
    const points = (this.points = [])
    this.sim = sim
    this.rules = [0.65, 0.7, 0.75]
    this.prev = this.rules.map(() => [])
    this.regions = []
    this.labels = new Int8Array(sim.sites.length)
    const s = sim.s
    for (let x = -156; x <= 156; x += 12)
      for (let y = -168; y <= 168; y += 12)
        for (let z = -96; z <= 96; z += 12) {
          if (radius2(x / s, y / s, z / s) > 1) continue
          const p = { x, y, z, id: points.length, links: [] },
            v = []
          for (const u of sim.sites) if (d2(p, u) <= 32 ** 2) v.push(u.id)
          p.group = Int32Array.from(v)
          for (const q of points)
            if (d2(p, q) <= 18 ** 2) {
              p.links.push(q.id)
              q.links.push(p.id)
            }
          points.push(p)
        }
  }
  samples() {
    const { points, labels } = this
    for (const p of points) {
      let b = 0,
        t = 0
      for (const i of p.group) {
        const v = labels[i]
        b += +(v === 1)
        t += +(v === 0)
      }
      p.fraction = b >= 50 ? b / (b + t) : 0
    }
  }
  detect(threshold, previous = []) {
    const { points, sim, labels } = this
    const used = new Uint8Array(points.length),
      result = []
    for (const p of points) {
      if (used[p.id] || p.fraction < threshold) continue
      const list = [p]
      used[p.id] = 1
      for (let i = 0; i < list.length; i++)
        for (const j of list[i].links) {
          if (used[j] || points[j].fraction < threshold) continue
          used[j] = 1
          list.push(points[j])
        }
      if (list.length < 14) continue
      const c = { x: 0, y: 0, z: 0 }
      for (const q of list) {
        c.x += q.x
        c.y += q.y
        c.z += q.z
      }
      for (const k of ['x', 'y', 'z']) c[k] /= list.length
      const ds = list.map((q) => d2(c, q)).sort((a, b) => a - b)
      const r = Math.sqrt(ds[Math.ceil(ds.length * 0.8) - 1])
      if (r < 18 || r > 88) continue
      let a = 0,
        b = 0,
        f = 0,
        d = 0,
        e = 0,
        g = 0
      for (const q of list) {
        const x = q.x - c.x,
          y = q.y - c.y,
          z = q.z - c.z
        a += x * x
        b += y * y
        f += z * z
        d += x * y
        e += x * z
        g += y * z
      }
      const shape =
        (27 * (a * b * f + 2 * d * e * g - a * g * g - b * e * e - f * d * d)) / (a + b + f) ** 3
      if (shape < 0.1) continue
      const R = Math.max(32, r)
      let n = 0,
        inB = 0,
        out = 0,
        outB = 0,
        fdc = 0
      for (const q of sim.sites) {
        if (labels[q.id] < 0) continue
        const u = d2(c, q)
        if (u <= R * R) {
          n++
          inB += labels[q.id]
        }
        if (u > (R + 12) ** 2 && u <= (R + 44) ** 2) {
          out++
          outB += labels[q.id]
        }
      }
      if (n < 100 || out < 100 || inB / n < threshold || inB / n - outB / out < 0.12) continue
      for (const q of sim.frc) if (d2(c, q) <= R ** 2 && q.fdc >= 0.5) fdc++
      result.push({
        ...c,
        R,
        shape,
        n,
        inB,
        inFraction: inB / n,
        rimFraction: outB / out,
        fdc,
        streak: 1,
        probes: list.length,
        boundary: radius2(c.x / sim.s, c.y / sim.s, c.z / sim.s) > 0.64 ? 1 : 0,
      })
    }
    const hits = []
    for (const a of result)
      for (const b of previous) if (d2(a, b) <= 32 ** 2) hits.push([d2(a, b), a, b])
    const taken = new Set()
    for (const [, a, b] of hits.sort((a, b) => a[0] - b[0])) {
      if (a.streak !== 1 || taken.has(b)) continue
      a.streak = b.streak + 1
      taken.add(b)
    }
    return result.sort((a, b) => b.probes - a.probes)
  }
  read() {
    this.labels.fill(-1)
    for (const c of this.sim.immune) this.labels[c.pos] = c.type
    this.samples()
    this.prev = this.rules.map((r, i) => this.detect(r, this.prev[i]))
    this.regions = this.prev[1]
    const [loose, persistent, strict] = this.prev.map((l) => l.filter((c) => c.streak >= 4).length)
    const sustained = this.regions.filter((c) => c.streak >= 4)
    return {
      candidate: this.regions.length,
      persistent,
      loose,
      strict,
      withFDC: sustained.filter((c) => c.fdc > 0).length,
      internal: sustained.filter((c) => !c.boundary).length,
      maxB: Math.max(...this.points.map((q) => q.fraction)),
    }
  }
  permutation(n = 99) {
    const r = random(this.sim.cfg.seed ^ 0x75676)
    const ids = this.sim.immune.map((c) => c.pos),
      orig = this.labels.slice(),
      labels = ids.map((i) => orig[i])
    let events = 0,
      max = 0
    for (let i = 0; i < n; i++) {
      shuffle(labels, r)
      for (let j = 0; j < ids.length; j++) this.labels[ids[j]] = labels[j]
      this.samples()
      const m = this.detect(0.7).length
      if (m) events++
      max = Math.max(m, max)
    }
    this.labels.set(orig)
    this.samples()
    return { shuffles: n, nullPositive: events, nullMax: max }
  }
}
export class Experiment {
  constructor(sim) {
    this.s = sim
    this.ob = new Observer(sim)
    this.centers = []
    this.scan()
  }
  scan() {
    Object.assign(this.s.history.at(-1), this.ob.read())
    for (const c of this.ob.regions) this.centers.push({ minute: this.s.time, ...c })
  }
  step() {
    this.s.step()
    if (this.s.time % 10 === 0) this.scan()
  }
}
