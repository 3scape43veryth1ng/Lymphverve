import { banks, neighbors, seedBank, s } from './initial.js'
import { Niche } from './fields.js'
import { Circuit } from './circuit.js'
import { streams, lymphocyte, volumes, walk, genes, markers } from './cells.js'
import { observer } from './observer.js'
import { credit } from '../v10/credit.js'
export const defaults = {
  F: 301,
  P: 301,
  M: 301,
  traffic: 302,
  pattern: 'anatomical',
  hours: 72,
  dose: 0,
  start: 24,
  duration: 6,
  il7: 1,
  baff: 1,
  thymus: 3.25,
  marrow: 8,
  selection: 0.4,
  entry: 1,
  exit: 1,
  recirculate: 1,
  pnad: 1,
  taxis: 1,
  proliferation: 1,
  vegf: 1,
  ifng: 1,
  th2: 0,
  th17: 0,
  dp: 15,
  k: 8,
  mu: 1.5,
  absorb: 1,
}
export function config(input) {
  const cfg = { ...defaults, ...input }
  for (const key in cfg) {
    if (!Object.hasOwn(defaults, key)) throw Error('Unknown setting ' + key)
    if (key !== 'pattern' && (!Number.isFinite(cfg[key]) || cfg[key] < 0))
      throw Error('Invalid ' + key)
  }
  for (const key of ['M', 'traffic', 'P', 'F', 'hours'])
    if (!Number.isSafeInteger(cfg[key]) || cfg[key] < 1) throw Error('Invalid ' + key)
  if (
    !banks.includes(cfg.F) ||
    !banks.includes(cfg.P) ||
    cfg.hours > 336 ||
    !cfg.mu ||
    !cfg.k ||
    cfg.selection > 1 ||
    cfg.pnad > 1 ||
    cfg.recirculate > 1 ||
    cfg.thymus > 100 ||
    cfg.marrow > 100 ||
    cfg.entry > 5 ||
    cfg.dose > 4
  )
    throw Error('Outside supported study range')
  return cfg
}
export class Maintenance {
  constructor(input = {}) {
    const cfg = config(input)
    Object.assign(this, streams(cfg.M, cfg.traffic))
    const { slots, cells, nodes, edges, initial } = seedBank(cfg.F, cfg.P, cfg.M, cfg.pattern)
    this.static = cells.filter((a) => a.t >= 2)
    this.packed = cells.reduce((n, a) => n + volumes[a.t], 0)
    this.material = initial.volume
    this.serial = initial.N
    this.minute = 0
    this.volume = 1
    this.slots = slots
    this.nodes = nodes
    this.edges = edges
    neighbors(this.slots)
    this.occ = cells
      .filter((a) => a.t < 2)
      .map((a) => {
        const c = lymphocyte(a.uid, a.t, 'node', this.identity)
        c.visits = 1
        c.resident = 720
        return c
      })
    while (this.occ.length < slots.length) this.occ.push(null)
    // The dynamics have no pattern, bank ID, zone map, follicle center or target population.
    const { pattern, F, P, M, traffic, hours, ...rates } = cfg
    this.cfg = rates
    this.circuit = new Circuit(this)
    this.env = new Niche(this)
  }
  step() {
    this.minute++
    this.env.step(this)
    walk(this)
    this.circuit.step(this)
  }
  census() {
    const env = this.env,
      flow = env.fluid
    const r = {
      minute: this.minute,
      volume: this.volume,
      packed: this.packed / (this.material * this.volume),
      slots: this.slots.length,
      tension: env.tension,
      lymph: env.lymph,
      growth: env.growth,
      regression: env.regression,
      vegf: env.vegf,
      ifng: env.ifng,
      antigen: env.antigen,
      presentation: env.presentation,
      efflux: flow.hyd.outflux,
      influx: flow.hyd.influx,
      absorbed: flow.hyd.absorbed,
      fluidError: flow.balance,
      fdc: this.nodes.filter((a) => a.fdc >= 0.5).length,
      N: this.static.length,
    }
    for (const t of [0, 1]) {
      const name = t ? 'B' : 'T'
      const live = this.occ.filter((a) => a?.t === t)
      r[name] = live.length
      r.N += live.length
      for (const [key, x] of Object.entries(this.circuit.budget[t])) r[key + name] = x
      for (const k of ['out', 'blood', 'queue', 'maturing']) r[k + name] = this.circuit[k][t].length
      r['total' + name] =
        r[name] + r['out' + name] + r['blood' + name] + r['queue' + name] + r['maturing' + name]
      const values = markers.map(() => 0),
        clones = new Map()
      let activated = 0,
        eff = 0,
        speed = 0
      for (const a of live) {
        const g = genes(a)
        for (let j = 0; j < values.length; j++) values[j] += g[j]
        if (a.act > 0.2) activated++
        if (a.eff > 0.3) eff++
        speed += a.steps
        clones.set(a.clone, 1 + (clones.get(a.clone) || 0))
      }
      r['active' + name] = activated
      r['effector' + name] = eff
      r['maxClone' + name] = Math.max(0, ...clones.values())
      r['hops' + name] = speed
      markers.forEach((k, i) => (r[name + '_' + k] = values[i] / Math.max(1, live.length)))
    }
    return r
  }
  snapshot() {
    return {
      minute: this.minute,
      scale: s * Math.cbrt(this.volume),
      rows: this.occ.flatMap((a, i) =>
        a
          ? [
              [
                a.id,
                a.t,
                i,
                a.clone,
                a.gen,
                a.visits,
                a.origin,
                a.steps,
                ...genes(a).map((x) => +x.toFixed(4)),
              ],
            ]
          : [],
      ),
      fdc: this.nodes.map((a) => +a.fdc.toFixed(4)),
    }
  }
  geometry() {
    const xyz = (a) => [a.x, a.y, a.z].map((x) => +(x * s).toFixed(3))
    return {
      slots: this.slots.map((p) => [...xyz(p), +p.wall.toFixed(3)]),
      nodes: this.nodes.map(xyz),
      edges: this.edges.map((e) => [e.i, e.j]),
      other: this.static.filter((a) => a.t < 4).map((a) => [...xyz(a), a.t]),
    }
  }
}
export function check(row, start) {
  if (!Object.values(row).every(Number.isFinite) || row.volume <= 0 || row.fluidError > 1e-6)
    throw Error('Invalid pressure or state')
  for (const t of ['T', 'B']) {
    const diff = (k) => row[k + t] - start[k + t]
    if (diff('') !== diff('admit') + diff('divisions') - diff('exits') - diff('deaths'))
      throw Error('Tissue balance ' + t)
    if (
      diff('total') !==
      diff('produced') -
        diff('failed') +
        diff('divisions') -
        diff('deaths') -
        diff('reservoirDeaths') -
        diff('diverted')
    )
      throw Error('System balance ' + t)
    if (diff('arrest') !== diff('admit') + diff('expired') + diff('queue'))
      throw Error('HEV waiting ' + t)
  }
}
export function run(input, notify = () => {}, saveEvery = 360) {
  const cfg = config(input),
    m = new Maintenance(cfg),
    read = observer(m)
  const result = { credit, cfg, markers, geometry: m.geometry(), rows: [], snapshots: [] }
  for (;;) {
    const row = { ...m.census(), ...read(m, true) }
    check(row, result.rows[0] ?? row)
    result.rows.push(row)
    const frame = !(m.minute % saveEvery) || m.minute === cfg.hours * 60 ? m.snapshot() : null
    if (frame) result.snapshots.push(frame)
    if (m.minute % 60 === 0) notify(row, frame, result)
    if (m.minute >= cfg.hours * 60) break
    for (let j = 0; j < 10; j++) m.step()
  }
  return result
}
