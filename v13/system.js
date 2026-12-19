// One resolved node, parallel peripheral nodes and a splenic pool.
// Every entry counts once. A daughter is a new ID, even when its clone has visited.
import { Random } from '../mouse/simulation.js'
import { lymphocyte, chance } from '../v12/cells.js'
import { poisson } from '../v12/circuit.js'
const kinds = ['CD4', 'CD8', 'B']
const newStats = () => ({
  offered: 0,
  arrested: 0,
  expired: 0,
  entered: 0,
  returned: 0,
  direct: 0,
  viaNode: 0,
  viaSpleen: 0,
  exit: 0,
  death: 0,
  firstDepartures: 0,
  nextHere: 0,
  nextElsewhere: 0,
})
export class System {
  constructor(m, options) {
    this.r = new Random(options.traffic ^ 987613)
    this.n = options.nodes - 1
    this.spl = options.spleen
    this.calendar = new Map()
    this.stats = Object.fromEntries(kinds.map((k) => [k, newStats()]))
    this.wait = []
    if (options.early) this.arrivals = []
    this.visits = []
    this.cohort = new Map()
    this.peripheral = Array.from({ length: this.n + 1 }, () => [0, 0])
    this.seen = new Set()
    // Stationary age distribution for exponential residence. These pools are finite.
    for (let t = 0; t < 2; t++) {
      const blood = m.circuit.blood[t].length
      for (let j = 0; j <= this.n; j++) {
        const count = poisson(this.r, blood * this.rate(j, t) * this.stay(j, t))
        for (let i = 0; i < count; i++) {
          const a = lymphocyte(++m.serial, t, j ? 'other LN' : 'spleen', this.r)
          this.send(m, a, j, true)
        }
      }
    }
  }
  seedMaturation(m) {
    for (const t of [0, 1]) {
      const hours = t ? 36 : 24,
        rate = m.cfg[t ? 'marrow' : 'thymus'],
        group = m.circuit.maturing[t]
      while (group.length < Math.round(hours * rate)) {
        const a = lymphocyte(++m.serial, t, t ? 'marrow' : 'thymus', this.r)
        a.ready = Math.ceil(hours * 60 * this.r.next())
        group.push(a)
      }
    }
  }
  rate(j, t) {
    return j ? (t ? 0.083 : 0.1) : this.spl * 0.34
  }
  stay(j, t) {
    return j ? (t ? 18 : 15) : 4
  }
  send(m, a, j, initial = false) {
    const t = a.t
    if (!initial && a.departed != null && !a.detour) {
      this.stats[a.kind].nextElsewhere++
      a.detour = j ? 'node' : 'spleen'
    }
    const time = Math.max(1, Math.ceil(-Math.log1p(-this.r.next()) * 60 * this.stay(j, t)))
    const end = m.minute + time + (j ? 90 : 0)
    if (!this.calendar.has(end)) this.calendar.set(end, [])
    this.calendar.get(end).push({ a, j, time })
    this.peripheral[j][t]++
  }
  route(m, t) {
    if (!t) {
      for (const { a, j, time } of this.calendar.get(m.minute) || []) {
        this.peripheral[j][a.t]--
        if (this.r.next() < chance(a.t ? 0.00085 : 0.00065, time)) {
          m.circuit.budget[a.t].reservoirDeaths++
          continue
        }
        a.act *= Math.exp(-time / 480)
        a.eff *= Math.exp(-time / 920)
        a.signal *= Math.exp(-time / 100)
        a.cycle *= Math.exp(-time / 360)
        m.circuit.blood[a.t].push(a)
      }
      this.calendar.delete(m.minute)
    }
    const arr = m.circuit.blood[t]
    const ext = this.rate(1, t) * this.n,
      rate = ext + this.rate(0, t)
    const count = poisson(this.r, (arr.length * rate) / 60)
    for (let j = 0; j < count && arr.length; j++) {
      const i = Math.floor(this.r.next() * arr.length)
      const a = arr[i]
      arr[i] = arr.at(-1)
      arr.pop()
      const dest = this.r.next() * rate < ext ? 1 + Math.floor(this.r.next() * this.n) : 0
      this.send(m, a, dest)
    }
  }
  offer(m, a) {
    m.bio.assign(a)
    this.stats[a.kind].offered++
  }
  arrest(m, a) {
    a.stopped = m.minute
    this.stats[a.kind].arrested++
  }
  expired(a) {
    this.stats[a.kind].expired++
  }
  admit(m, a) {
    const s = this.stats[a.kind]
    s.entered++
    this.wait.push([a.kind, m.minute - a.stopped])
    if (a.departed != null) {
      s.returned++
      if (a.detour === 'node') s.viaNode++
      else if (a.detour === 'spleen') s.viaSpleen++
      else {
        s.direct++
        s.nextHere++
      }
      const c = this.cohort.get(a.id)
      if (c && c.back == null) c.back = m.minute
    }
    a.entered = m.minute
    if (this.arrivals)
      this.arrivals.push([
        a.id,
        a.kind,
        a.origin,
        a.visits,
        m.minute,
        a.profile,
        a.fate,
        ...m.bio.pathRecord(a).slice(0, 2),
      ])
    a.departed = null
    a.detour = null
    a.firstTouch = null
  }
  touch(m, a) {
    a.firstTouch = m.minute
  }
  visit(a, end, outcome) {
    // New visits only. Initial residents have unknown entry time.
    if (a.entered == null) return null
    return [a.kind, a.id, a.entered, end, a.firstTouch, outcome]
  }
  leave(m, a, death) {
    const record = this.visit(a, m.minute, death ? 'death' : 'exit')
    if (record) this.visits.push(record)
    const s = this.stats[a.kind]
    if (death) {
      s.death++
      return
    }
    s.exit++
    if (!this.cohort.has(a.id)) {
      this.cohort.set(a.id, { kind: a.kind, left: m.minute, back: null })
      s.firstDepartures++
    }
    a.departed = m.minute
    a.detour = null
  }
  finish(m) {
    const records = this.visits.slice()
    for (const a of m.occ)
      if (a) {
        const row = this.visit(a, m.minute, 'censored')
        if (row) records.push(row)
      }
    return {
      ...(this.arrivals ? { arrivals: this.arrivals } : {}),
      stats: this.stats,
      wait: this.wait,
      visits: records,
      cohort: [...this.cohort].map(([id, a]) => [id, a.kind, a.left, a.back]),
      pools: this.peripheral,
    }
  }
  census(row) {
    for (const t of [0, 1]) {
      const name = t ? 'B' : 'T'
      const v = (k) =>
        kinds.filter((k) => (k === 'B') === !!t).reduce((n, c) => n + this.stats[c][k], 0)
      row['spleen' + name] = this.peripheral[0][t]
      row['elsewhere' + name] = this.peripheral.slice(1).reduce((n, a) => n + a[t], 0)
      row['total' + name] += row['spleen' + name] + row['elsewhere' + name]
      for (const k of ['offered', 'direct', 'viaNode', 'viaSpleen', 'nextHere', 'nextElsewhere'])
        row[k + name] = v(k)
      if (
        v('returned') !== row['returned' + name] ||
        v('entered') !== row['admit' + name] ||
        v('direct') + v('viaNode') + v('viaSpleen') !== v('returned')
      )
        throw Error('Return ledger mismatch')
    }
  }
}
