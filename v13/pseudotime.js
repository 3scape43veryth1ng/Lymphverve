// A readout of transcriptional similarity. Never an age, clock or fate controller.
import graph from './diffusion.json' with { type: 'json' }
const { n } = graph
const clamp = (x) => Math.max(0, Math.min(1, x))
const sat = (x) => x / (1 + x)
export const isNewSource = (a) => a.origin === 'thymus' || a.origin === 'marrow'
export function coordinate(kind, modules) {
  if (modules.every((x) => x === 0)) return null
  const [i, j, k] = modules.map((x) => Math.round(n * clamp(x)))
  return graph.byType[kind].grid[(i * (n + 1) + j) * (n + 1) + k] / 10000
}
export function restingProfiles(lib) {
  const groups = { CD4: [], CD8: [], B: [] }
  const data = lib.profiles.map((row, index) => {
    const type = row[1]
    const g = graph.byType[type]
    if (!g) return null
    const values = g.groups.map((keys) => keys.map((key) => row[4 + lib.genes.indexOf(key)]))
    const modules = values.map((v) => v.reduce((a, x) => a + sat(x), 0) / v.length)
    const baseline = coordinate(type, modules)
    const eligible =
      values[0].filter((x) => x > 0).length >= 2 && modules[1] === 0 && modules[2] === 0
    if (eligible) groups[type].push({ index, baseline })
    return { baseline, modules }
  })
  const early = {}
  for (const [kind, arr] of Object.entries(groups)) {
    arr.sort((a, b) => a.baseline - b.baseline)
    // Include ties. New cells can borrow more than one identity.
    const bound = arr[Math.ceil(arr.length / 2) - 1]?.baseline
    early[kind] = arr.filter((x) => x.baseline <= bound).map((x) => x.index)
  }
  return { data, early }
}
export function project(a, record) {
  const [homing, early, late] = record.modules
  if (record.baseline == null) return null
  // Response scores perturb a measured anchor in module space. This bridge is a hypothesis.
  const response =
    (a.act + a.eff + (a.fate === 'Tfh' ? a.act + a.eff : 0) + (a.t ? 0 : a.act * a.eff)) / 5
  const gc = a.fate === 'GC B'
  const fate = (gc || a.fate === 'Tfh' ? 0.65 + 0.35 * a.eff : 0) + (a.fate === 'Plasma' ? 0.9 : 0)
  const differentiation = (a.cycle + (gc ? a.cycle : 0) + fate) / 4
  return coordinate(a.kind, [
    homing * (1 - 0.4 * a.act),
    early + (1 - early) * response,
    late + (1 - late) * differentiation,
  ])
}
