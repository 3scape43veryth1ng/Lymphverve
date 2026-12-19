import { Model } from '../naive/model.js'
import { Assay } from './assay.js'
import { Boundary, conditions } from './model.js'
export function simulation(arm, seed) {
  if (!Object.hasOwn(conditions, arm)) throw Error('Unknown model')
  const cfg = { normal: true, pulse: 0, depth: 8, seed }
  return arm === 'v5' ? new Model(cfg) : new Boundary({ ...cfg, ...conditions[arm][1] })
}
const pos = (p) => [p.x, p.y, p.z]
export function geometry(s, an) {
  return {
    sites: s.sites.map(pos),
    s: s.s,
    frc: s.frc.map((a) => a.id),
    edges: s.edges.map((e) => [e.a.index, e.b.index]),
    points: an.points.map(pos),
    summary: s.summary,
  }
}
export function frame(s, an) {
  const cells = new Uint8Array(s.sites.length),
    labels = new Int8Array(cells.length).fill(-1)
  for (const c of s.immune) {
    cells[c.pos] = c.type + 1
    labels[c.pos] = c.type
  }
  const nodes = s.frc.map((a) => [a.fdc, a.cx, a.cc, a.lt].map((q) => Math.round(q * 10000)))
  // Match precision of the offline trajectory archive in the observer only.
  const prev = an.sim
  an.sim = {
    sites: s.sites,
    s: s.s,
    frc: s.frc.map((p, i) => ({ x: p.x, y: p.y, z: p.z, fdc: nodes[i][0] * 0.0001 })),
  }
  const rows = an.sample(labels)
  an.sim = prev
  return {
    time: s.time,
    cells: Array.from(cells).join(''),
    nodes,
    probes: an.points.map((p) => Math.floor(10000 * p.fraction + 1e-8)),
    stats: rows.map((r) => r.measures),
    regions: rows.map((r) => r.regions),
    excess: s.history.at(-1).Bexcess,
  }
}
export function run(arm, seed, end, emit) {
  const s = simulation(arm, seed),
    an = new Assay(s)
  emit({ geometry: geometry(s, an), arm, seed })
  for (;;) {
    emit({ frame: frame(s, an) })
    if (s.time >= end) break
    for (let i = 0; i < 10; i++) s.step()
  }
  emit({ done: true })
}
