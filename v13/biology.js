import { isNewSource, project, restingProfiles } from './pseudotime.js'
import { Random } from '../mouse/simulation.js'
import { chance, genes, markers } from '../v12/cells.js'
import { radius2, clamp } from '../organ/anatomy.js'
import lib from './profiles.json' with { type: 'json' }
export const panel = [
  ...markers,
  'Bcl6',
  'Aicda',
  'Prdm1',
  'Icos',
  'Pdcd1',
  'Gpr183',
  'pERK',
  'pAKT',
]
export const profiles = lib
const relax = (x, y, tau) => x + (y - x) * -Math.expm1(-5 / tau)
const zone = (p) =>
  p.ifz
    ? 'IFZ'
    : p.border
      ? 'T–B interface'
      : p.localB > 0.6
        ? 'B-rich'
        : p.localB < 0.4
          ? 'T-rich'
          : 'Mixed'
const sat = (x) => x / (x + 1)
const types = ['CD4', 'CD8', 'B', 'cDC1', 'cDC2', 'mDC', 'Mac']
const same = (t, k) =>
  t === 1
    ? k === 'B'
    : t === 0
      ? ['CD4', 'CD8'].includes(k)
      : t === 2
        ? ['cDC1', 'cDC2', 'mDC'].includes(k)
        : k === 'Mac'
export function validateAtlas(db) {
  if (
    !Array.isArray(db.genes) ||
    !lib.genes.every((k, i) => db.genes[i] === k) ||
    db.genes.length !== lib.genes.length
  )
    throw Error('Unexpected gene panel')
  if (!Array.isArray(db.profiles) || db.profiles.length > 100000)
    throw Error('Expected a profile table')
  const ids = new Set(),
    found = new Set()
  for (const row of db.profiles) {
    if (
      !Array.isArray(row) ||
      row.length !== 4 + db.genes.length ||
      !types.includes(row[1]) ||
      typeof row[0] !== 'string' ||
      ids.has(row[0]) ||
      row.slice(2).some((v) => !Number.isFinite(v) || v < 0 || v > 25) ||
      row[2] > 1 ||
      row[3] > 1
    )
      throw Error('Invalid RNA profile')
    ids.add(row[0])
    found.add(row[1])
  }
  if (!types.every((k) => found.has(k))) throw Error('Missing reference subtype')
  if (
    !Array.isArray(db.spots) ||
    !db.spots.length ||
    db.spots.length > 5000 ||
    db.spots.some(
      (p) =>
        !Array.isArray(p) ||
        p.length !== 3 ||
        p.some((v) => !Number.isFinite(v) || Math.abs(v) > 1) ||
        p[2] < 0,
    )
  )
    throw Error('Invalid spatial reference')
  return { ...lib, profiles: db.profiles, spots: db.spots }
}
export class Biology {
  constructor(m, opt, reference) {
    this.lib = reference ? validateAtlas(reference) : lib
    this.pool = Array.from({ length: 4 }, (_, t) =>
      this.lib.profiles.map((a, i) => (same(t, a[1]) ? i : -1)).filter((i) => i >= 0),
    )
    this.panel = this.lib.genes
    if (opt.early) {
      this.path = restingProfiles(this.lib)
      this.source = new Random(opt.traffic ^ 943332)
      for (const [k, v] of Object.entries(this.path.early))
        if (!v.length)
          throw Error(
            'No eligible resting ' + k + ' profiles. Choose unfiltered supply or a larger atlas.',
          )
    }
    this.r = new Random(opt.traffic ^ 25263)
    this.fate = new Random(opt.traffic ^ 9173)
    this.peptide = opt.epitope
    this.size = opt.repertoire
    this.md = opt.mobility
    this.help = opt.help
    this.events = {
      tfhBorn: 0,
      gcBorn: 0,
      selected: 0,
      rejected: 0,
      plasmaBorn: 0,
      linkedContacts: 0,
    }
    for (const p of m.slots) p.rim = clamp((Math.sqrt(radius2(p.x, p.y, p.z)) - 0.49) / 0.33)
    for (const n of m.nodes) n.rim = clamp((Math.sqrt(radius2(n.x, n.y, n.z)) - 0.49) / 0.33)
    // No template is retained. This section contributes to the initial rank only.
    if (opt.pattern === 'section' || opt.pattern === 'experienced') {
      const filled = m.slots.filter((p) => m.occ[p.id])
      const rank = filled
        .map((p) => {
          let s = 0,
            n = 0
          for (const [x, y, b] of this.lib.spots) {
            const w = Math.exp(-((p.x / 246 - x) ** 2 + (p.y / 350 - y) ** 2) / 0.028)
            s += w * b
            n += w
          }
          return [p.id, s / (n + 1e-9) + 0.18 * p.rim + 0.025 * this.r.next()]
        })
        .sort((a, b) => b[1] - a[1])
      const both = m.occ.filter(Boolean).sort((a, b) => b.t - a.t)
      rank.forEach(([id], i) => {
        m.occ[id] = both[i]
      })
      for (const node of m.nodes) {
        let n = 1,
          b = 0
        for (const { p, w } of node.neighborhood)
          if (m.occ[p.id]) {
            n += w
            b += w * m.occ[p.id].t
          }
        node.fdc = clamp((b / n - 0.26) * 1.6)
      }
    }
    for (const a of m.occ) if (a) this.assign(a)
    for (const a of m.static)
      if (a.t === 2 || a.t === 3) {
        a.profile = this.r.pick(this.pool[a.t])
        a.kind = this.lib.profiles[a.profile][1]
      }
    // Use nearby measured DC subtype diversity for the presentation term.
    for (const p of m.slots) {
      p.dcCue = 0
      for (const a of m.static)
        if (a.t === 2 && Math.hypot(p.x - a.x, p.y - a.y, p.z - a.z) * 0.36 < 12) {
          p.dcCue = Math.max(p.dcCue, a.kind === 'cDC2' ? 1 : a.kind === 'mDC' ? 0.9 : 0.68)
        }
    }
    this.regions(m)
    if (opt.pattern === 'experienced') this.recall(m)
  }
  assign(a) {
    if (a.kind) return
    a.profile = this.r.pick(this.pool[a.t])
    if (this.path && isNewSource(a)) {
      const kind = this.lib.profiles[a.profile][1]
      a.profile = this.source.pick(this.path.early[kind])
    }
    const row = this.lib.profiles[a.profile]
    a.kind = row[1]
    a.fate = 'Naive'
    a.specificity = Math.floor(this.r.next() * this.size)
    a.affinity = 0.35 + 0.65 * this.r.next()
    a.erk = 0
    a.akt = 0
    a.licensed = 0
    a.help = 0
    a.retained = 0
    a.selected = 0
    a.present = 0
    const score = (k) => sat(row[4 + this.panel.indexOf(k)])
    a.r7 = 0.87 + 0.27 * score('Ccr7')
    a.x5 = 0.91 + 0.28 * score('Cxcr5')
    a.ox = 0.045 + 0.13 * score('Gpr183')
    a.homing = 0.84 + 0.16 * score('Sell')
    a.support = 0.87 + 0.25 * score(a.t ? 'Tnfrsf13c' : 'Il7r')
    a.baseExit =
      (a.kind === 'CD4' ? 1.2 : a.kind === 'CD8' ? 0.88 : 1) * (0.89 + 0.25 * score('S1pr1'))
    a.egress = a.baseExit
    // Neutral contribution for unmapped proteins. No structural inference of affinity.
    a.mobile = 1 + this.md * row[3] * (row[2] - 0.45)
    a.relay = 0.88 + 0.16 * score(a.t ? 'Syk' : 'Lck') + 0.08 * score('Mapk1')
  }
  regions(m) {
    const occupied = m.occ
    let border = 0,
      ifz = 0
    for (const p of m.slots) {
      let b = 0,
        n = 0
      for (const j of p.near)
        if (occupied[j]) {
          n++
          b += occupied[j].t
        }
      p.localB = b / Math.max(1, n)
      p.border = n >= 4 && p.localB >= 0.3 && p.localB <= 0.7
      if (p.border) border++
    }
    // A cortical gap must see separate B-rich neighborhoods on opposing sides.
    for (const p of m.slots) {
      p.ifz = false
      if (p.rim > 0.35 && p.localB < 0.5) {
        const dirs = []
        for (const k of p.links) {
          const a = k.a
          if (a.fdc < 0.5) continue
          const v = [a.x - p.x, a.y - p.y, a.z - p.z]
          const d = Math.hypot(...v)
          if (d * 0.36 < 8) continue
          if (dirs.some((u) => u[0] * v[0] + u[1] * v[1] + u[2] * v[2] < -0.25 * d)) {
            p.ifz = true
            ifz++
            break
          }
          dirs.push(v.map((x) => x / d))
        }
      }
    }
    this.border = border
    this.ifz = ifz
  }
  recall(m) {
    const centers = m.slots.filter((p) => p.localB > 0.75 && m.occ[p.id]?.t === 1)
    const picked = []
    for (const p of centers) {
      if (picked.some((o) => Math.hypot(o.x - p.x, o.y - p.y, o.z - p.z) * 0.36 < 75)) continue
      picked.push(p)
      if (picked.length === 2) break
    }
    for (const p of m.slots) {
      const a = m.occ[p.id]
      if (!a || !picked.some((o) => Math.hypot(o.x - p.x, o.y - p.y, o.z - p.z) * 0.36 < 23))
        continue
      if (!a.t && a.kind !== 'CD4') continue
      a.fate = a.t ? 'GC B' : 'Tfh'
      a.specificity = this.peptide
      a.act = 0.6
      a.eff = 0.5
      a.licensed = 1
      a.present = a.t ? 0.9 : 0
      a.retained = 0.8
      a.help = 0.6
      for (const k of p.links) k.a.archive = 0.8
    }
  }
  movement(a, b, p, q, d7, d5) {
    const ox = q.ox - p.ox
    return bias(a, d7, d5, ox) - (b ? bias(b, d7, d5, ox) : 0)
  }
  prepare(m) {
    this.regions(m)
    for (const n of m.nodes) {
      let signal = 0,
        near = 0
      for (const { p, w } of n.neighborhood) {
        signal += p.ag * w
        near += w
      }
      n.archive = relax(
        n.archive || 0,
        (n.fdc * signal) / Math.max(0.01, near),
        signal > 0.001 ? 220 : 3100,
      )
    }
    for (const p of m.slots) {
      let b = 0,
        h = 0,
        store = 0
      for (const k of p.links) store = Math.max(store, k.a.archive * k.w)
      p.store = store
      for (const j of p.near) {
        const a = m.occ[j]
        if (!a || a.specificity !== this.peptide) continue
        if (a.t) b = Math.max(b, a.present)
        else if (a.kind === 'CD4') h = Math.max(h, a.act * (a.fate === 'Tfh' ? 1 : 0.4))
      }
      p.cognateB = b
      p.cognateT = h * this.help
    }
  }
  update(m, a, p) {
    const r = this.fate
    const available = clamp((a.t ? p.baff : p.il7) * a.support)
    a.survival = relax(a.survival, available, 240)
    const death =
      (a.t ? 0.00085 : 0.00065) + 0.029 * (1 - a.survival) ** 5 + 0.008 * a.eff * (1 - a.act)
    if (m.life.next() < chance(death, 5)) return -1
    const hit = a.specificity === this.peptide
    const trigger = hit
      ? a.affinity * (a.t ? Math.max(p.ag, p.store) : p.dcCue * m.env.presentation)
      : 0
    const stimulus = clamp(trigger * a.mobile * a.relay)
    a.erk = relax(a.erk, stimulus, 15)
    a.akt = relax(a.akt, clamp(0.3 * available + 0.7 * stimulus), 40)
    if (!hit || !(trigger || a.act || a.signal || a.licensed)) return 0
    a.signal = relax(a.signal, a.erk, 95)
    if (a.t) {
      a.present = relax(a.present, a.signal, 120)
      a.help = relax(a.help, p.cognateT, 240)
      if (a.present > 0.04 && p.cognateT > 0.1) this.events.linkedContacts++
    } else {
      a.licensed = relax(a.licensed, trigger, trigger > 0.01 ? 120 : 1400)
      a.help = relax(a.help, p.cognateB, 270)
    }
    const drive = a.signal / (a.signal + 0.045)
    const act = a.t ? drive * (0.22 + (0.78 * a.help) / (0.016 + a.help)) : drive
    a.act = relax(a.act, act, act > a.act ? 75 : 640)
    a.eff = relax(a.eff, clamp((a.act - 0.14) / 0.55), 620)
    const memory = a.fate === 'Tfh' || a.fate === 'GC B'
    a.egress = a.baseExit * (memory ? 0.22 : a.fate === 'Plasma' ? 0.5 : 1)
    if (
      a.kind === 'CD4' &&
      a.fate === 'Naive' &&
      a.licensed > 0.01 &&
      a.help > 0.003 &&
      a.act > 0.2 &&
      this.help &&
      r.next() < chance(0.17 * a.eff, 5)
    ) {
      a.fate = 'Tfh'
      this.events.tfhBorn++
    }
    if (
      a.t &&
      a.fate === 'Naive' &&
      a.help > 0.01 &&
      p.store > 0.01 &&
      a.act > 0.19 &&
      r.next() < chance(0.23 * a.eff, 5)
    ) {
      a.fate = 'GC B'
      this.events.gcBorn++
    }
    if (a.fate === 'GC B') {
      a.retained = relax(a.retained, Math.min(1, 8 * p.store) * a.affinity, 330)
      if (r.next() < chance(0.07, 5)) {
        const success = clamp((a.affinity * (0.2 + 0.8 * a.retained) * a.help) / (0.012 + a.help))
        if (r.next() < success) {
          a.selected++
          this.events.selected++
        } else {
          this.events.rejected++
          return -1
        }
      }
      if (a.selected && a.act > 0.22 && r.next() < chance(0.04 * a.selected, 5)) {
        a.fate = 'Plasma'
        this.events.plasmaBorn++
      }
    }
    a.cycle = relax(a.cycle, a.fate === 'Plasma' ? 0 : a.act * a.eff, 390)
    return m.division.next() < chance(m.cfg.proliferation * 0.16 * a.cycle, 5) ? 1 : 0
  }
  daughter(m, a, mother) {
    if (this.path) a.parentID = mother.id
    a.visits = 1
    a.entered = null
    a.firstTouch = null
    a.departed = null
    a.detour = null
    if (a.fate === 'GC B') a.affinity = clamp(a.affinity + 0.06 * this.fate.norm())
  }
  scores(a) {
    const y = genes(a)
    const gc = a.fate === 'GC B',
      tfh = a.fate === 'Tfh',
      pl = a.fate === 'Plasma'
    y[2] = clamp(y[2] * a.r7)
    y[3] = clamp(y[3] * a.x5 + (tfh ? 0.3 : 0))
    return [
      ...y,
      gc || tfh ? 0.65 + 0.35 * a.eff : 0,
      gc ? a.cycle : 0,
      pl ? 0.9 : 0,
      tfh ? a.act : 0,
      tfh ? a.eff : 0,
      a.ox / 0.18,
      a.erk,
      a.akt,
    ]
  }
  pathRecord(a) {
    if (!this.path) return []
    const reference = this.path.data[a.profile]
    return [reference.baseline, project(a, reference), a.parentID ?? null, a.entered ?? null]
  }
  describe(a, p) {
    return [
      a.profile,
      a.fate,
      zone(p),
      a.specificity,
      a.affinity,
      a.selected,
      p.x5,
      p.r7,
      p.ag,
      p.store || 0,
      ...this.pathRecord(a),
    ]
  }
}
function bias(a, y, x, z) {
  const f = a.fate
  if (f === 'GC B') return 1.24 * a.x5 * x + 0.03 * y
  if (f === 'Tfh') return 0.65 * a.x5 * x + 0.38 * y
  if (f === 'Plasma') return 0.15 * y - 0.15 * x
  return (
    a.ox * z +
    (a.t
      ? (1 - 0.5 * a.act) * a.x5 * x + (0.12 + 0.6 * a.act) * a.r7 * y
      : (1 - 0.58 * a.act) * a.r7 * y + (0.08 + 0.5 * a.act) * a.x5 * x)
  )
}
