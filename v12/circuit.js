import { chance, lymphocyte, updateCell, volumes } from './cells.js'

const fields = [
  'admit',
  'returned',
  'newAdmit',
  'exits',
  'deaths',
  'divisions',
  'blocked',
  'produced',
  'mature',
  'failed',
  'cellMin',
  'sinusMin',
  'arrest',
  'expired',
  'visitMin',
  'firstExits',
  'diverted',
  'reservoirDeaths',
]
export function poisson(r, mean) {
  let n = 0,
    t = 0
  while ((t -= Math.log1p(-r.next())) < mean) n++
  return n
}
export class Circuit {
  constructor(m) {
    this.out = [[], []]
    this.blood = [[], []]
    this.maturing = [[], []]
    this.queue = [[], []]
    this.budget = [0, 1].map(() => Object.fromEntries(fields.map((k) => [k, 0])))
    for (const t of [0, 1]) {
      const add = (source) => lymphocyte(++m.serial, t, source, m.identity)
      for (let j = 0; j < (t ? 1250 : 1600); j++) this.blood[t].push(add('circulating'))
      for (let j = 0; j < (t ? 142 : 255); j++) {
        const a = add('lymph')
        a.ready = Math.ceil(135 * m.birth.next())
        this.out[t].push(a)
      }
      const hours = t ? 36 : 24
      for (let j = 0; j < Math.round(hours * m.cfg[t ? 'marrow' : 'thymus']); j++) {
        const a = add(t ? 'marrow' : 'thymus')
        a.ready = Math.ceil(60 * hours * m.birth.next())
        this.maturing[t].push(a)
      }
    }
  }
  mature(m, t) {
    const r = m.birth,
      c = m.cfg,
      l = this.budget[t],
      delay = t ? 36 : 24
    // Upstream flux is defined independently of tissue counts. B cells pass a splenic selection proxy.
    const n = poisson(r, c[t ? 'marrow' : 'thymus'] / 60)
    for (let j = 0; j < n; j++) {
      const a = lymphocyte(++m.serial, t, t ? 'marrow' : 'thymus', m.identity)
      a.ready = m.minute + Math.round(delay * 60 * (0.5 + r.next()))
      this.maturing[t].push(a)
      l.produced++
    }
    let k = 0
    for (const a of this.maturing[t]) {
      if (a.ready > m.minute) {
        this.maturing[t][k++] = a
        continue
      }
      if (t && r.next() > c.selection) {
        l.failed++
        continue
      }
      l.mature++
      this.blood[t].push(a)
    }
    this.maturing[t].length = k
  }
  deliver(m, t) {
    m.system?.route(m, t)
    this.mature(m, t)
    const l = this.budget[t],
      arr = this.blood[t],
      pool = this.out[t]
    let k = 0
    for (const a of pool) {
      if (m.minute >= a.ready) arr.push(a)
      else pool[k++] = a
    }
    pool.length = k
    if (m.minute % 10 === 0) {
      k = 0
      for (const a of arr) {
        if (m.externalDeath.next() < chance(t ? 0.00085 : 0.00065, 10)) {
          l.reservoirDeaths++
          continue
        }
        a.act *= 0.98
        a.eff *= 0.988
        a.signal *= 0.91
        a.cycle *= 0.975
        arr[k++] = a
      }
      arr.length = k
    }
    const r = m.bloodFlow,
      env = m.env,
      slots = m.slots
    // Finite systemic reservoir, PNAd availability and effective HEV area.
    const offered = poisson(
      r,
      (arr.length *
        (t ? 0.155 : 0.19) *
        m.cfg.entry *
        m.volume ** (2 / 3) *
        (1 + 0.85 * env.swell)) /
        60,
    )
    for (let j = 0; j < offered && arr.length; j++) {
      const lane = r.pick(env.lanes)
      if (!lane.length) continue
      const idx = Math.floor(r.next() * arr.length),
        a = arr[idx]
      m.system?.offer(m, a)
      const local = slots[r.pick(lane)]
      const cue = (t ? 0.3 : 0.51) * local.r7 + 0.38
      if (r.next() >= (m.cfg.pnad * (a.homing ?? 1) * 0.91 * cue) / (cue + 0.14)) continue
      arr[idx] = arr.at(-1)
      arr.pop()
      m.system?.arrest(m, a)
      this.queue[t].push({
        a,
        lane,
        delay: m.minute + 1 + Math.floor(2 * r.next()),
        limit: m.minute + 8,
      })
      m.portals?.enter(m, this.queue[t].at(-1))
      l.arrest++
    }
    k = 0
    for (const q of this.queue[t]) {
      const a = q.a
      if (m.minute >= q.limit) {
        m.system?.expired(a)
        l.expired++
        arr.push(a)
        continue
      }
      let i = -1
      if (m.minute >= q.delay)
        for (let j = 0; j < 4; j++) {
          const v = r.pick(q.lane)
          if (!m.occ[v]) {
            i = v
            break
          }
        }
      if (i < 0) {
        this.queue[t][k++] = q
        continue
      }
      m.portals?.release(m, q, i)
      m.system?.admit(m, a)
      if (a.visits) l.returned++
      else if (a.origin === 'marrow' || a.origin === 'thymus') l.newAdmit++
      a.visits++
      a.resident = 0
      a.access = 0
      m.occ[i] = a
      m.packed += volumes[t]
      l.admit++
    }
    this.queue[t].length = k
  }
  exit(m) {
    const env = m.env
    for (const p of env.sinus) {
      const a = m.occ[p.id]
      if (!a || !p.access) continue
      const l = this.budget[a.t]
      if (m.system && a.firstTouch == null) m.system.touch(m, a)
      l.sinusMin += p.access
      a.access += p.access
      const s1pr1 = (1 - Math.exp(-a.resident / 45)) / (1 + 6 * a.act)
      const retain = 1 + 0.42 * (a.t ? 0.2 : 1) * p.r7
      const hazard =
        (m.cfg.exit * (a.egress ?? 1) * (a.t ? 2.55 : 2.45) * s1pr1 * p.access * env.capture) /
        retain
      if (m.exit.next() >= chance(hazard)) continue
      m.system?.leave(m, a, false)
      l.exits++
      if (a.visits > 1) l.visitMin += a.resident
      else l.firstExits++
      m.packed -= volumes[a.t]
      m.occ[p.id] = null
      // Lymph, thoracic duct and other systemic transit lumped together.
      a.ready = m.minute + 45 + Math.floor(m.exit.next() * 91)
      if (m.cfg.recirculate === 1 || m.exit.next() < m.cfg.recirculate) this.out[a.t].push(a)
      else l.diverted++
    }
  }
  turnover(m) {
    const divide = []
    for (const p of m.slots) {
      const a = m.occ[p.id]
      if (!a) continue
      const l = this.budget[a.t]
      a.resident++
      l.cellMin++
      if (m.minute % 5) continue
      const result = m.bio ? m.bio.update(m, a, p) : updateCell(m, a, p, 5)
      if (result < 0) {
        m.system?.leave(m, a, true)
        m.occ[p.id] = null
        m.packed -= volumes[a.t]
        l.deaths++
      }
      if (result > 0) divide.push([a, p])
    }
    for (const [a, p] of divide) {
      const l = this.budget[a.t]
      const empty = p.near.filter((i) => !m.occ[i])
      if (!empty.length) {
        l.blocked++
        continue
      }
      const i = m.division.pick(empty)
      a.gen++
      a.cycle *= 0.64
      m.occ[i] = {
        ...a,
        id: ++m.serial,
        origin: 'division',
        steps: 0,
        resident: 0,
        access: 0,
        born: m.minute,
      }
      m.bio?.daughter(m, m.occ[i], a)
      m.packed += volumes[a.t]
      l.divisions++
    }
  }
  step(m) {
    this.turnover(m)
    this.exit(m)
    // Do not privilege a lineage at crowded HEVs.
    const first = m.minute % 2
    this.deliver(m, first)
    this.deliver(m, 1 - first)
  }
}
