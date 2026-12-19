import { tissue, random, order, shuffle, clamp, mean } from './tissue.js'
import { phenotypes, atlas } from '../follicle/stroma.js'
import markers from '../interaction/markers.json' with { type: 'json' }
export const defaults = {
  seed: 42,
  depth: 14,
  degree: 8,
  size: 1,
  feedback: 1,
  guidance: 1,
  gain: 1,
  cxcr5: 1,
  flow: 1,
  stim: 240,
  pulse: 1,
  duration: 45,
  width: 0.002,
  dc: 1,
  bcr: 1,
  recognition: 1,
  cd40: 1,
  il21: 1,
  traffic: 1,
}
export const labels = ['T', 'B', 'DC', 'FRC']
export const fateLabels = [
  'Naïve',
  'Activated',
  'Tfh-like',
  'Effector T-like',
  'GC B-like',
  'Plasma-like',
  'DC with antigen',
  'Stromal cells',
  'Resting DC',
]
export const groups = ['cx', 'cc', 'il', 'ba', 'ox']
const profile = ['Cxcl13', 'Ccl19', 'Ccl21a', 'Il7', 'Tnfsf13b', 'Ch25h', 'Cyp7b1', 'Hsd3b7'].map(
  (g) => {
    const a = phenotypes.map((p) => markers[p][g] ?? atlas.atlas[p][g])
    return a.map((v) => v / Math.max(...a))
  },
)
const expr = (a, i) => {
  const v = profile[i]
  return v[0] * a.high + v[1] * a.low + v[2] * a.mrc + v[3] * a.fdc
}
const hill = (v, k) => (v * v) / (v * v + k * k)
const mix = (y, x, r) => y + (x - y) * r
const gene = (x, k) => x ** 3 / (x ** 3 + k ** 3)
export function phase(c) {
  if (c.type === 3) return 7
  if (c.type === 2) return c.present > 0.04 ? 6 : 8
  if (c.bcl6 >= 0.45 && c.bcl6 > c.prdm + 0.12) return c.type === 0 ? 2 : 4
  if (c.prdm >= 0.45 && c.prdm > c.bcl6 + 0.12) return c.type === 0 ? 3 : 5
  return c.act >= 0.24 ? 1 : 0
}
export class Model {
  constructor(options = { normal: true, depth: 8, pulse: 0 }) {
    this.cfg = { ...defaults, ...options }
    const cfg = this.cfg
    if (
      !Number.isInteger(cfg.seed) ||
      cfg.seed < 1 ||
      cfg.seed > 2147483647 ||
      !(cfg.normal ? [6, 8, 10] : [10, 14, 20]).includes(cfg.depth) ||
      ![0.84, 1, 1.2].includes(cfg.size) ||
      ![4, 8, 10].includes(cfg.degree)
    )
      throw Error('Invalid geometry')
    for (const key of [
      'feedback',
      'guidance',
      'cxcr5',
      'flow',
      'dc',
      'bcr',
      'recognition',
      'cd40',
      'il21',
      'traffic',
    ])
      if (![0, 1].includes(cfg[key])) throw Error(key)
    if (
      ![0.002, 0.00002, 0.0002].includes(cfg.width) ||
      ![1, 2, 4].includes(cfg.gain) ||
      ![0, 1].includes(cfg.pulse) ||
      !Number.isInteger(cfg.stim) ||
      cfg.stim < 0 ||
      cfg.stim > 1440 ||
      cfg.duration !== 45
    )
      throw Error('Invalid settings')
    Object.assign(this, tissue(cfg))
    this.time = 0
    this.nextId = 0
    this.history = []
    this.pairs = []
    this.closed = []
    this.tot = { entered: 0, left: 0, bonds: 0, tEver: 0, bEver: 0, dcVisits: 0, bTvisits: 0 }
    const st = random(cfg.seed ^ 0x21ff92ab)
    this.motion = random(cfg.seed ^ 0x7ac15e5d)
    this.chemRand = random(cfg.seed ^ 0x371adc91)
    this.birthRand = random(cfg.seed ^ 0x356ef9ad)
    this.trafficRand = random(cfg.seed ^ 0x4a4a932)
    const n = this.sites.length
    this.walk = order(n, st)
    this.occ = new Array(n).fill(null)
    this.cells = []
    this.immune = []
    this.dcs = []
    this.port = this.sites.filter((p) => p.reg === 3 && !this.chosen.has(p.id))
    this.exit = this.sites.filter((p) => p.reg === 2 && !this.chosen.has(p.id))
    for (const a of this.frc) {
      a.cell = this.add(a.id, 3)
      a.cell.node = a
      a.afferent = Math.exp(
        -((a.x / this.s + 235) ** 2 + (a.y / this.s) ** 2 + (a.z / this.s) ** 2) / (2 * 118 ** 2),
      )
    }
    // Optional aggregate reference prior. The DC draw, density and positions stay unchanged.
    if (cfg.bShare != null && (!Number.isFinite(cfg.bShare) || cfg.bShare < 0 || cfg.bShare > 1))
      throw Error('Invalid lymphocyte share')
    const tLimit = cfg.bShare == null ? 0.545 : 0.966 * (1 - cfg.bShare)
    let count = Math.round(n * 0.84) - this.frc.length
    for (const i of order(n, st)) {
      if (this.occ[i]) continue
      const u = st()
      this.add(i, u < tLimit ? 0 : u < 0.966 ? 1 : 2)
      if (!--count) break
    }
    this.summary.density = (this.cells.length / this.summary.volume_um3) * 1e9
    this.summary.cellCount = this.cells.length
    this.summary.t0 = this.immune.filter((c) => !c.type).length
    this.summary.b0 = this.immune.length - this.summary.t0
    this.summary.dc0 = this.dcs.length
    this.fields = Array.from({ length: 6 }, () => new Float64Array(n))
    this.stroma(false)
    this.fieldUpdate()
    this.history.push(this.metrics())
  }
  add(pos, type) {
    const r = this.birthRand
    const c = {
      uid: this.nextId++,
      type,
      pos,
      r: r(),
      entered: this.time,
      left: 0,
      stim: 0,
      load: 0,
      present: 0,
      co: 0,
      act: 0,
      icos: 0,
      cd40: 0,
      il21: 0,
      help: 0,
      bcl6: 0,
      prdm: 0,
      irf: 0,
      first: -1,
      firstFate: -1,
      partner: null,
      lock: 0,
      moves: 0,
      path: 0,
      support: 0,
      c7: type === 0 ? 1 : 0.24,
      x5: type === 1 ? this.cfg.cxcr5 : 0.06,
      ebi: 0,
      contact: 0,
      tCR: 0,
      cd28: 0,
    }
    this.cells.push(c)
    this.occ[pos] = c
    if (type < 2) this.immune.push(c)
    if (type === 2) this.dcs.push(c)
    return c
  }
  stroma(update = true) {
    const { cfg, frc } = this
    for (const a of frc) {
      a.ltIn = 0
      a.total = 0
      a.bt = 0
      a.tt = 0
    }
    for (const c of this.immune) {
      const p = this.sites[c.pos],
        b = c.type
      const a = p.a,
        d = p.b,
        v = p.t
      if (b) p.soma.bt++
      else p.soma.tt++
      if (p.gap > 5.15) continue
      const ligand = b ? 0.65 + 0.63 * this.fields[0][c.pos] * cfg.cxcr5 : 0
      a.ltIn += ligand * (1 - v)
      d.ltIn += ligand * v
      a.total += 1 - v
      d.total += v
    }
    for (const a of frc) {
      if (update) {
        const L = (cfg.feedback * a.ltIn) / (a.total + 1.5)
        a.lt = mix(a.lt, L, 0.11)
        a.tnf = mix(a.tnf, (cfg.feedback * a.bt) / (a.bt + a.tt + 1), 0.09)
        const S = gene(a.lt, 0.46)
        const gate = hill(a.lt, 0.51) * hill(a.tnf, 0.45)
        a.fdc = clamp(a.fdc + 0.04 * a.mrc * gate - 0.011 * a.fdc * (1 - gate))
        a.mrc = clamp(mix(a.mrc, S * (1 - a.fdc), 0.05), 0, 1 - a.fdc)
        a.high = ((1 - a.fdc - a.mrc) * a.tt) / (a.tt + a.bt + 3)
        a.low = 1 - a.fdc - a.mrc - a.high
      }
      a.cx = expr(a, 0) * (1 + (cfg.gain - 1) * a.fdc)
      a.cc = 0.45 * expr(a, 1) + 0.55 * expr(a, 2)
      a.il = expr(a, 3)
      a.ba = expr(a, 4)
      a.ox = (expr(a, 5) * expr(a, 6)) / (1 + expr(a, 7))
    }
    // Exchange along connected stromal processes. No imposed territorial labels.
    for (const a of frc) {
      let x = 0,
        y = 0
      for (const b of a.links) {
        x += b.cx
        y += b.cc
      }
      a.X = mix(a.cx, x / a.links.length, 0.21)
      a.Y = mix(a.cc, y / a.links.length, 0.21)
    }
  }
  transport() {
    const { cfg, frc } = this
    if (this.time < cfg.stim || !cfg.pulse) return
    const on = this.time < cfg.stim + cfg.duration
    for (const a of frc) a.increment = (on ? 0.26 * a.afferent : 0) - a.antigen * 0.018
    for (const e of this.edges)
      if (e.pipe) {
        const { a, b } = e
        const velocity = clamp((a.P - b.P) * 0.004, -0.012, 0.012) * cfg.flow
        const flux = 0.074 * (a.antigen - b.antigen) + velocity * (velocity >= 0 ? a.antigen : b.antigen)
        a.increment -= flux
        b.increment += flux
      }
    for (const a of frc) a.antigen = Math.max(0, a.antigen + a.increment)
  }
  fieldUpdate() {
    const [X, Y, I, B, O, A] = this.fields
    for (const p of this.sites) {
      let x = 0,
        y = 0,
        i = 0,
        b = 0,
        o = 0,
        a = 0
      const list = p.sources
      for (let j = 0; j < list.length; j++) {
        const q = list[j][0],
          v = list[j][1]
        x += v * q.X
        y += v * q.Y
        i += v * q.il
        b += v * q.ba
        o += v * q.ox
        a += v * q.antigen
      }
      const k = p.id
      X[k] = x
      Y[k] = y
      I[k] = i
      B[k] = b
      O[k] = o
      A[k] = a
    }
  }
  move() {
    const { cfg, motion: r, occ, sites, walk } = this
    const [X, Y, , , O] = this.fields
    shuffle(walk, r)
    for (let w = 0; w < walk.length; w++) {
      const i = walk[w],
        a = occ[i]
      if (!a || a.type >= 2 || a.partner) continue
      const p = sites[i],
        k = (r() * p.near.length) | 0,
        j = p.near[k],
        b = occ[j]
      if (b && (b.type >= 2 || b.partner)) continue
      const ed = p.edge[k],
        q = sites[j]
      const chi =
        (X[j] - X[i]) * (a.x5 - (b ? b.x5 : 0)) +
        (Y[j] - Y[i]) * (a.c7 - (b ? b.c7 : 0)) +
        0.55 * (O[j] - O[i]) * (a.ebi - (b ? b.ebi : 0))
      const bias = clamp(6.7 * chi + 0.08 * cfg.flow * ed[1] * (b ? 0 : 1), -7, 7)
      const rate = cfg.guidance
        ? clamp(0.5 * (ed[0] + 0.85) + (0.13 * (p.gap - q.gap)) / this.gap, 0.35, 1.35)
        : 1
      if (r() > Math.min(0.98, (rate * (a.type ? 0.84 : 1.05)) / (1 + Math.exp(-bias)))) continue
      a.pos = j
      a.moves++
      a.path += this.gap
      if (b) {
        b.pos = i
        b.moves++
        b.path += this.gap
      }
      occ[j] = a
      occ[i] = b
    }
  }
  traffic() {
    if (!this.cfg.traffic || !this.exit.length || !this.port.length) return
    const r = this.trafficRand
    // Density-preserving turnover. Replace only exiting resting cells. Keep the same class.
    for (let i = 0; i < Math.round(this.immune.length / 360); i++) {
      const p = this.exit[(r() * this.exit.length) | 0],
        c = this.occ[p.id]
      if (!c || c.partner || c.type > 1 || c.act > 0.1 || c.present > 0.03) continue
      let id = -1
      for (let j = 0; j < 6; j++) {
        const u = this.port[(r() * this.port.length) | 0]
        if (!this.occ[u.id]) {
          id = u.id
          break
        }
      }
      if (id < 0) continue
      const at = this.immune.indexOf(c)
      c.left = this.time + 1
      this.occ[p.id] = null
      const newborn = this.add(id, c.type)
      newborn.entered = this.time + 1
      this.immune[at] = this.immune.pop()
      this.tot.left++
      this.tot.entered++
    }
  }
  step() {
    const live = this.cfg.pulse && this.time >= this.cfg.stim
    if (this.time % 2 === 0) this.stroma()
    if (live) this.transport()
    if (live || this.time % 2 === 0) this.fieldUpdate()
    if (live) this.immunity()
    if (this.time % 2 === 0)
      for (const c of this.immune) c.support = mix(c.support, this.fields[c.type ? 3 : 2][c.pos], 0.09)
    this.move()
    this.traffic()
    this.time++
    if (this.time % 10 === 0) this.history.push(this.metrics())
  }
  immunity() {
    const { cfg, sites, occ } = this,
      A = this.fields[5]
    // Synthetic, dimensionless specificity space. There is no pre-labelled responsive cohort.
    for (const d of this.dcs) {
      d.load = mix(d.load, hill(A[d.pos], 0.035), 0.12)
      d.present = mix(d.present, d.load, 0.042)
      d.co = mix(d.co, hill(d.load, 0.22), 0.026)
    }
    for (const c of this.immune) {
      if (c.type === 1) {
        const affinity = hill(cfg.width, Math.abs(c.r - 0.31))
        const capture = cfg.bcr * hill(A[c.pos], 0.018) * affinity
        c.load = mix(c.load, capture, capture > c.load ? 0.17 : 0.009)
        c.present = mix(c.present, c.load, 0.035)
        c.stim = mix(c.stim, c.load, 0.042)
      } else {
        const affinity = hill(cfg.width, Math.abs(c.r - 0.69))
        let t = 0,
          co = 0
        if (cfg.dc)
          for (const j of sites[c.pos].near) {
            const q = occ[j]
            if (q?.type !== 2) continue
            if (q.present > 0.04) this.tot.dcVisits++
            t = Math.max(t, q.present * affinity)
            co = Math.max(co, q.co)
          }
        c.tCR = mix(c.tCR, t, 0.095)
        c.cd28 = mix(c.cd28, co, 0.095)
        c.stim = mix(c.stim, hill(c.tCR, 0.045) * hill(c.cd28, 0.065), 0.052)
      }
      const ev = hill(c.stim, c.type ? 0.255 : 0.2)
      c.act = mix(c.act, ev, ev > c.act ? 0.057 : 0.007)
      if (c.first < 0 && c.act >= 0.24) {
        c.first = this.time + 1
        this.tot[c.type ? 'bEver' : 'tEver']++
      }
    }
    const kept = []
    for (const p of this.pairs) {
      if (this.chemRand() < 1 - Math.exp(-1 / (6 + 31 * p.score))) {
        this.closed.push(this.record(p, true))
        p.t.partner = p.b.partner = null
        p.t.lock = p.b.lock = this.time + 4
      } else kept.push(p)
    }
    this.pairs = kept
    for (const t of this.immune) {
      if (t.type || t.partner || t.lock > this.time || t.act < 0.08) continue
      let best = null,
        w = 0
      for (const j of sites[t.pos].near) {
        const b = occ[j]
        if (!b || b.type !== 1 || b.partner || b.lock > this.time) continue
        if (b.present > 0.04) this.tot.bTvisits++
        const val = cfg.recognition * hill(cfg.width, Math.abs(t.r - 0.69)) * b.present * t.act
        if (val > w) {
          best = b
          w = val
        }
      }
      if (best && this.chemRand() < hill(w, 0.13)) {
        const p = { t, b: best, start: this.time, minutes: 0, score: w }
        t.partner = best
        best.partner = t
        this.pairs.push(p)
        this.tot.bonds++
      }
    }
    for (const p of this.pairs) p.minutes++
    // Signaling is synchronous. ICOS from the last minute is read before being updated.
    for (const c of this.immune)
      if (c.type === 1) {
        const t = c.partner
        const x = t ? t.act * (0.48 + 0.52 * t.icos) : 0
        c.cd40 = mix(c.cd40, cfg.cd40 * x, 0.12)
        c.il21 = mix(c.il21, cfg.il21 * x * (0.55 + 0.45 * (t?.bcl6 ?? 0)), 0.095)
        c.help = mix(c.help, Math.sqrt(c.cd40 * c.il21), 0.045)
      }
    for (const c of this.immune) {
      const b = c.type === 1
      if (!b) c.icos = mix(c.icos, c.partner ? c.partner.act : 0, 0.088)
      if (c.partner) c.contact++
      // Competing continuous expression programmes. Classification never drives a transition.
      const h = b ? hill(c.help, 0.105) : hill(c.icos, 0.12)
      const active = hill(c.act, 0.32)
      c.irf = mix(
        c.irf,
        active * (b ? 0.28 * c.stim + 0.72 * hill(c.cd40, 0.28) : 0.7 * c.stim + 0.3 * c.cd28),
        0.025,
      )
      const x = b ? 0.86 * h + 0.22 * hill(c.il21, 0.21) : 0.32 * hill(c.stim, 0.22) + 0.72 * h
      const y = b
        ? 0.22 * hill(c.act, 0.4) + 0.95 * gene(c.irf, 0.46)
        : 0.82 * hill(c.irf, 0.41) + 0.12 * hill(c.stim, 0.32)
      const B = (active * (x + 0.64 * gene(c.bcl6, 0.39))) / (1 + 4.1 * c.prdm * c.prdm)
      const P = (active * (y + 0.7 * gene(c.prdm, 0.41))) / (1 + 4.1 * c.bcl6 * c.bcl6)
      c.bcl6 = mix(c.bcl6, clamp(B), 0.014)
      c.prdm = mix(c.prdm, clamp(P), 0.014)
      if (c.firstFate < 0 && phase(c) >= 2) c.firstFate = this.time + 1
      c.c7 = b ? 0.24 + 0.88 * c.act * (1 - c.help) : 1 - 0.67 * c.act
      c.x5 = b ? cfg.cxcr5 * (1 - 0.55 * c.prdm) : 0.06 + 0.52 * c.act + 0.55 * c.bcl6
      c.ebi = b ? c.act * (1 - c.bcl6) : 0
    }
  }
  record(p, ended = false) {
    return { T: p.t.uid, B: p.b.uid, start: p.start, minutes: p.minutes, score: p.score, ended: +ended }
  }
  metrics() {
    const states = new Array(6).fill(0)
    let t = 0,
      b = 0,
      nT = 0,
      nB = 0,
      help = 0,
      ms = 0,
      activeT = 0,
      activeB = 0
    let h = 0,
      diff = 0,
      bt = 0
    for (const c of this.immune) {
      states[phase(c)]++
      if (c.type) {
        nB++
        b += c.act
        help += c.help
        activeB += +(c.act >= 0.24)
      } else {
        nT++
        t += c.act
        activeT += +(c.act >= 0.24)
      }
      ms += c.moves
      for (const j of this.sites[c.pos].near) {
        const o = this.occ[j]
        if (o && o.type < 2) {
          h++
          diff += +(o.type !== c.type)
          if (c.type) bt++
        }
      }
    }
    const N = nT + nB
    return {
      minute: this.time,
      nT,
      nB,
      nDC: this.dcs.length,
      nFRC: this.frc.length,
      antigen: mean(this.frc.map((a) => a.antigen)),
      loadedDC: this.dcs.filter((d) => d.present > 0.04).length,
      presentingB: this.immune.reduce((a, c) => a + +(c.type === 1 && c.present > 0.04), 0),
      activeT,
      activeB,
      tfh: states[2],
      effT: states[3],
      gcB: states[4],
      plasma: states[5],
      Tactivation: t / nT,
      Bactivation: b / nB,
      Bhelp: help,
      paired: this.pairs.length,
      ...this.tot,
      fdc: this.frc.filter((a) => a.fdc >= 0.5).length,
      meanLT: mean(this.frc.map((a) => a.lt)),
      cxSD: Math.sqrt(
        Math.max(0, mean(this.frc.map((a) => a.cx ** 2)) - mean(this.frc.map((a) => a.cx)) ** 2),
      ),
      unlike_pct: (100 * diff) / h,
      Bexcess: 100 * (1 - (diff * 0.5) / bt - (nB - 1) / (N - 1)),
      steps: ms,
    }
  }
}
