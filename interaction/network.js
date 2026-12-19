import { H, M, DT, clamp, radius2, transport, flow } from '../mouse/flow.js'
import { phenotypes } from '../follicle/stroma.js'
import means from './markers.json' with { type: 'json' }
export const names = ['Il7', 'Tnfsf13b', 'Ch25h', 'Cyp7b1', 'Hsd3b7', 'Vegfa', 'Vegfc']
const signature = names.map((key) => {
  const p = phenotypes.map((n) => means[n][key])
  return p.map((v) => v / Math.max(...p))
})
const field = () => new Float64Array(M)
const relax = (x, v, tau) => x + (v - x) * (1 - Math.exp(-DT / tau))
const occ = (x, k) => x / (k + x)
// No use of spatial labels to assign cohorts. Separate hash streams keep all
// cohorts and potential dissociation events paired across interventions.
export function draw(seed, id, salt) {
  let v = seed ^ Math.imul(id + 1, 0x6412db57) ^ Math.imul(salt, 0x7153db25)
  v = Math.imul(v ^ (v >>> 16), 0x7feb352d)
  v = Math.imul(v ^ (v >>> 15), 0x846ca68b)
  return ((v ^ (v >>> 16)) >>> 0) / 4294967296
}
export function initialize(c, seed) {
  const p = draw(seed, c.uid, 8)
  c.tag = c.t < 2 && p < 0.2 ? (p < 0.1 ? 1 : 2) : 0
  c.effector = c.t === 0 && p >= 0.2 && p < 0.32
  c.partner = null
  c.lockUntil = 0
  c.support = c.icos = c.il21 = c.cd40 = c.help = c.bcl = c.tether = c.lastHelp = c.duration = 0
  c.c7 = c.x5 = 1
  c.directLT = 0
  c.reached = false
  if (c.t === 5) c.marker = new Float64Array(names.length)
}
export class Network {
  constructor(s, g, bins) {
    this.s = s
    this.g = g
    this.bins = bins
    this.chem = [field(), field(), field()]
    this.source = [field(), field(), field()]
    this.loss = field()
    this.pro = field()
    this.anti = field()
    this.lymph = g.active.filter((i) => g.region[i] === 1 || g.exit[i])
    this.capacity = field().fill(1)
    this.mult = field().fill(1)
    this.positive = field()
    this.negative = field()
    this.Bfield = Array.from({ length: M }, () => [])
    this.encounters = []
    this.active = []
    this.closed = []
    this.boundTotal = this.helped = this.long = this.firstHelp = this.linkSeconds = 0
    this.previous = new Set()
    this.closeTotal = this.wrongTotal = this.matchTotal = 0
    for (const c of s.cells) initialize(c, s.cfg.seed)
  }
  // A B cell can signal to both ends of its nearest FRC process, with weights
  // summing to one. A point-like node body is also eligible. No B is counted twice.
  sampleLT() {
    const { s, g, Bfield, bins } = this
    for (const i of g.active) Bfield[i].length = 0
    for (const b of s.cells)
      if (b.t === 1) {
        Bfield[b.idx].push(b)
        b.near = Infinity
        b.owner = null
      }
    const nodeHit = (a, b) => {
      const x = b.x - a.x,
        y = b.y - a.y,
        z = b.z - a.z,
        d = x * x + y * y + z * z
      const n = Math.max(1, Math.ceil(Math.sqrt(d) / 20))
      for (let j = 0; j <= (a === b ? 0 : n); j++) {
        const i = g.at(a.x + (x * j) / n, a.y + (y * j) / n, a.z + (z * j) / n)
        for (const [off] of bins) {
          const list = Bfield[i + off]
          if (!list?.length) continue
          for (const c of list) {
            const u = c.x - a.x,
              v = c.y - a.y,
              w = c.z - a.z
            const t = d ? clamp((x * u + y * v + z * w) / d) : 0
            const dist =
              Math.sqrt((u - x * t) ** 2 + (v - y * t) ** 2 + (w - z * t) ** 2) * s.scale -
              c.rad -
              (d ? 1.8 : a.rad)
            if (dist > 1.5 || dist >= c.near) continue
            c.near = dist
            c.owner = a
            c.other = b
            c.lambda = t
          }
        }
      }
    }
    for (const a of s.nodes) {
      a.directLT = 0
      nodeHit(a, a)
    }
    for (const { a, b } of s.edges) nodeHit(a, b)
    this.contacts = 0
    for (const c of s.cells)
      if (c.t === 1 && c.owner) {
        const l = 0.66 + s.cfg.induction * 1.45 * c.recept[1]
        c.owner.directLT += l * (1 - c.lambda)
        c.other.directLT += l * c.lambda
        this.contacts++
      }
  }
  sources() {
    const { s, source, loss, pro, anti } = this,
      { cfg } = s
    for (const f of source) f.fill(0)
    loss.fill(0)
    pro.fill(0)
    anti.fill(0)
    for (const a of s.nodes) {
      const w = a.w,
        m = a.marker,
        i = a.idx
      for (let k = 0; k < signature.length; k++) {
        const p = signature[k]
        m[k] = w[0] * p[0] + w[1] * p[1] + w[2] * p[2] + w[3] * p[3]
      }
      source[0][i] += 0.04 * m[0] * cfg.il7
      source[1][i] += 0.04 * m[1] * cfg.baff
      source[2][i] += 0.055 * m[2] * m[3]
      loss[i] += 0.008 * m[4]
      pro[i] += 0.4 * (m[5] + m[6]) * (1 + cfg.ltvegf * a.lt)
    }
    for (const c of s.cells) {
      if (c.t === 0 && c.effector) anti[c.idx] += 1
      if (c.t === 1) pro[c.idx] += cfg.bvegf * (0.09 + (cfg.primed && c.tag ? 0.35 : 0))
      if (c.t === 2 || c.t === 3) pro[c.idx] += 0.35
    }
  }
  transport() {
    const { s, g, chem, source, loss } = this
    for (let k = 0; k < 3; k++) {
      const D = ([8, 12, 16][k] * s.cfg.diff) / s.cfg.mu,
        c = chem[k]
      const count = Math.ceil((DT * ((6 * D) / H ** 2 + (6 * s.hyd.max) / H + 0.055)) / 0.77)
      for (let u = 0; u < count; u++) {
        const dt = DT / count
        transport(g, s.hyd, c, s.tmp, D, dt / s.scale ** 2)
        for (const i of g.active) {
          c[i] =
            (c[i] * (u ? 1 : (s.dilution ?? 1)) + (dt * s.cfg.source * source[k][i]) / s.scale ** 3) /
            (1 + dt * (0.009 + (k === 2 ? loss[i] : 0.00055 * s.pop[k][i])))
        }
      }
    }
  }
  // Long-timescale hypothesis represented by changes to an existing lumen,
  // without generating new vessels. Recompute the pressure solve sparingly.
  vessel() {
    const { s, bins, capacity, lymph, pro, anti } = this,
      { cfg } = s
    let average = 0
    for (const i of lymph) {
      let p = 0,
        q = 0
      for (const [off, w] of bins) {
        p += w * pro[i + off]
        q += w * anti[i + off]
      }
      const plus = (this.positive[i] = occ(p, 3))
      const minus = (this.negative[i] = cfg.ifng * occ(q, 1.4) + 0.3 * cfg.airway2 + 0.3 * cfg.airway17)
      const target = clamp(1 + 0.58 * plus - 0.62 * minus, 0.45, 1.65)
      capacity[i] += (1 - Math.exp(-10 / 480)) * (target - capacity[i])
      average += capacity[i]
    }
    this.mean = average / lymph.length
    if (cfg.remodelLV && (s.time + DT) % 120 === 0) this.hydraulics()
  }
  hydraulics() {
    const { s, g } = this,
      { cfg } = s
    for (const i of this.lymph) this.mult[i] = cfg.remodelLV ? this.capacity[i] ** 2 : 1
    s.hyd = flow(g, cfg.k, cfg.dp, cfg.mu, this.mult)
  }
  // Each mechanical T-B contact is logged as an encounter on entry only.
  // A stationary recognition event here means identity compatibility, not
  // affinity estimation. Even cognate cells must still meet in the 3D model.
  pair() {
    const { s } = this,
      { cfg, time } = s
    const present = new Set(),
      valid = new Set(s.cells)
    for (const [t, b] of this.encounters) {
      const key = t.uid * 1e7 + b.uid
      present.add(key)
      if (!this.previous.has(key)) {
        this.closeTotal++
        if (cfg.primed && t.tag && b.tag) {
          if (t.tag === b.tag) this.matchTotal++
          else this.wrongTotal++
        }
      }
    }
    this.previous = present
    const kept = []
    for (const pair of this.active) {
      const { t, b } = pair
      const d = Math.hypot(t.x - b.x, t.y - b.y, t.z - b.z) * s.scale
      const release = draw(cfg.seed, t.uid + 17 * b.uid, time + 97) < 1 - Math.exp(-DT / cfg.bondTau)
      if (
        !valid.has(t) ||
        !valid.has(b) ||
        !cfg.primed ||
        !cfg.cognate ||
        d > t.rad + b.rad + 2.5 ||
        release
      ) {
        this.closed.push(this.record(pair, true))
        t.partner = b.partner = null
        t.duration = b.duration = 0
        t.lockUntil = b.lockUntil = time + 90
      } else kept.push(pair)
    }
    this.active = kept
    // Nearest contact first, then stable IDs in case of ties.
    this.encounters.sort((a, b) => a[2] - b[2] || a[0].uid - b[0].uid || a[1].uid - b[1].uid)
    for (const [t, b] of this.encounters) {
      if (
        !cfg.primed ||
        !cfg.cognate ||
        !t.tag ||
        t.tag !== b.tag ||
        t.partner ||
        b.partner ||
        time < t.lockUntil ||
        time < b.lockUntil
      )
        continue
      t.partner = b
      b.partner = t
      this.boundTotal++
      this.active.push({ t, b, start: time, seconds: 0, help: 0 })
    }
  }
  record(p, ended = false) {
    return {
      t_id: p.t.uid + 1,
      b_id: p.b.uid + 1,
      tag: p.t.tag,
      start_s: p.start,
      duration_s: p.seconds,
      help_s: p.help,
      ended: +ended,
    }
  }
  update() {
    const { s } = this,
      { cfg } = s
    for (const p of this.active) {
      p.seconds += DT
      p.t.duration = p.b.duration = p.seconds
      this.linkSeconds += DT
      if (p.seconds === 600) this.long++
      if (p.seconds >= 30 && cfg.cd40 && cfg.il21) {
        p.help += DT
        if (p.help === DT) this.firstHelp++
        if (!p.b.reached) {
          p.b.reached = true
          this.helped++
        }
      }
    }
    for (const c of s.cells) {
      if (c.t > 1) continue
      const B = c.t === 1,
        eligible = cfg.primed && c.tag
      const local = this.g.sample(this.chem[c.t], c.x, c.y, c.z)
      c.support = relax(c.support, occ(local, 0.48), 65)
      c.bcl = relax(c.bcl, c.support, 340)
      const paired = c.partner && c.duration >= 30
      if (!B) c.icos = relax(c.icos, paired ? cfg.icos : 0, 44)
      else {
        // B -> T from the preceding step, then T -> B. Avoid cell-order dependence.
        c.cd40 = relax(c.cd40, paired ? cfg.cd40 * (0.55 + 0.45 * c.partner.lastHelp) : 0, 30)
        c.il21 = relax(c.il21, paired ? cfg.il21 * (0.35 + 0.65 * c.partner.lastHelp) : 0, 46)
        c.help = relax(c.help, c.cd40 * c.il21, 98)
      }
      const shift = eligible && cfg.retune
      c.c7 = shift ? (B ? 1 + 2.5 * (1 - c.help) : 0.43) : 1
      c.x5 = shift ? (B ? 1 : 4.7 + 1.6 * c.icos) : 1
    }
    for (const t of s.cells) if (t.t === 0) t.lastHelp = t.icos
  }
  // The pair is motile. Preserve repulsion in the core mechanics and limit
  // extension by coupling the displacements, with a small restoring force.
  couple() {
    for (const { t, b } of this.active) {
      const x = t.x - b.x,
        y = t.y - b.y,
        z = t.z - b.z,
        d = Math.hypot(x, y, z) || 0.001
      const r = (t.rad + b.rad + 0.35) / this.s.scale
      const pull = clamp((d - r) * 0.24, -0.32, 0.32) / d
      const dirs = [x, y, z]
      for (const [i, key] of ['x', 'y', 'z'].entries()) {
        const vt = t[key] - t['old' + key],
          vb = b[key] - b['old' + key]
        const joint = 0.35 * vt + 0.65 * vb
        t[key] += 0.8 * (joint - vt) - 0.5 * pull * dirs[i]
        b[key] += 0.8 * (joint - vb) + 0.5 * pull * dirs[i]
      }
      for (const q of [t, b]) {
        if (radius2(q.x, q.y, q.z) > 0.966) {
          q.x = q.oldx
          q.y = q.oldy
          q.z = q.oldz
        }
        const delta = Math.hypot(q.x - q.oldx, q.y - q.oldy, q.z - q.oldz) * this.s.scale
        q.path += delta - q.speed * DT
        q.speed = delta / DT
      }
    }
  }
  metrics() {
    let t = 0,
      b = 0,
      il = 0,
      baff = 0,
      cd = 0,
      il21 = 0,
      help = 0,
      icos = 0
    for (const c of this.s.cells) {
      if (c.t === 0) {
        t++
        il += c.support
        icos += c.icos
      }
      if (c.t === 1) {
        b++
        baff += c.support
        cd += c.cd40
        il21 += c.il21
        help += c.help
      }
    }
    return {
      contactsTB: this.closeTotal,
      match: this.matchTotal,
      wrong: this.wrongTotal,
      formed: this.boundTotal,
      paired: this.active.length,
      minutes: this.linkSeconds / 60,
      over600: this.long,
      helped: this.helped,
      CD40: cd,
      IL21: il21,
      ICOS: icos,
      helpIndex: help,
      IL7R: il / (t || 1),
      BAFFR: baff / (b || 1),
      bFRC: this.contacts || 0,
      LV: this.mean ?? 1,
      Q: this.s.hyd.influx,
      balance: this.s.hyd.err,
    }
  }
}
