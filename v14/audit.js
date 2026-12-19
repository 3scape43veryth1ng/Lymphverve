// Numerical experiments and held-out checks. There are no manually labeled GC
// barcodes available to the simulation. That test runs separately in assemble.py.
import { Human, flow, cells, s, observed } from './model.js'
import { transfer, estimate, bridge, matchGroups } from './transfer.js'
import { csv, parseText } from '../atlas/data.js'
import fs from 'node:fs'
const root = 'v14/results/'
fs.mkdirSync(root, { recursive: true })
const write = (name, data) => fs.writeFileSync(root + name, data)
function pearson(x, y) {
  const n = x.length
  const mean = (x) => x.reduce((s, v) => s + v, 0) / n
  const a = mean(x),
    b = mean(y)
  let xx = 0,
    yy = 0,
    xy = 0
  for (let i = 0; i < n; i++) {
    xx += (x[i] - a) ** 2
    yy += (y[i] - b) ** 2
    xy += (x[i] - a) * (y[i] - b)
  }
  return xy / Math.sqrt(xx * yy)
}
function ranks(values) {
  const ix = Array.from(values.keys()).sort((a, b) => values[a] - values[b])
  const r = new Float64Array(values.length)
  for (let j = 0; j < ix.length;) {
    let k = j + 1
    while (k < ix.length && values[ix[k]] === values[ix[j]]) k++
    for (let i = j; i < k; i++) r[ix[i]] = (j + k - 1) / 2
    j = k
  }
  return r
}
const rho = (a, b) => pearson(ranks(a), ranks(b))
const single = transfer(fs.readFileSync('atlas/examples/sc_mouse.csv', 'utf8'))
const sc = {}
const groups = { B: 'B', Plasma: 'B', CD4: 'T', CD8: 'T', T: 'T' }
let correct = 0,
  total = 0,
  assignable = 0
for (const r of single.rows) {
  const k = r.original,
    g = matchGroups[r.match] ?? 'unassigned'
  const row = (sc[k] ??= {})
  row[g] = (row[g] ?? 0) + 1
  if (['Mature B cells', 'CD4 T cells', 'CD8 T cells'].includes(k)) {
    total++
    if (r.match >= 0) assignable++
    if (groups[g] === (k === 'Mature B cells' ? 'B' : 'T')) correct++
  }
}
const text = fs.readFileSync('atlas/examples/visium_pbs.csv', 'utf8')
const { header, rows } = parseText(text)
const spatial = transfer(text, { exclude: ['Ms4a1', 'Cd3e'] })
const comparison = []
for (const gene of ['Ms4a1', 'Cd3e']) {
  const expected = [],
    projected = []
  for (let i = 0; i < rows.length; i++) {
    const k = estimate(spatial.rows[i], bridge.mouse.indexOf(gene))
    if (k === null) continue
    projected.push(k)
    expected.push(
      Math.log1p((10000 * Number(rows[i][header.indexOf(gene)])) / spatial.rows[i].total),
    )
  }
  comparison.push({ gene, spots: expected.length, rho: rho(expected, projected) })
}
const simulation = [
  [
    'seed',
    'start',
    'guidance',
    'minutes',
    'B_count_spatial_Pearson',
    'T_count_spatial_Pearson',
    'site_changes',
    'moved_from_start',
    'tracer_remaining',
    'cells',
    'pressure_repulsion',
    'motion_axes',
    'max_spot_density',
    'B_fraction_Pearson',
    'T_fraction_Pearson',
  ],
]
const factors = [
  [false, 1, 1, [1, 1, 1, 1], 'all'],
  [false, 0, 1, [1, 1, 1, 1], 'off'],
  [true, 1, 1, [1, 1, 1, 1], 'all'],
  [true, 0, 1, [1, 1, 1, 1], 'off'],
  [false, 1, 0, [1, 1, 1, 1], 'all'],
  [false, 1, 1, [1, 1, 1, 0], 'no CXCL12'],
  [false, 1, 1, [0, 1, 1, 1], 'no CXCL13'],
  [false, 1, 1, [1, 0, 0, 1], 'no CCR7 ligands'],
]
for (const seed of [301, 302, 303]) {
  for (const [mixed, taxis, crowding, weights, label] of factors) {
    const model = new Human(cells, { seed, mixed, taxis, crowding, weights })
    model.pulse(model.spot[0])
    for (const minute of [0, 60, 360]) {
      model.advance(minute - model.minute)
      const b = new Float64Array(s.xy.length),
        t = b.slice(),
        p = b.slice()
      let changed = 0
      for (let h = 0; h < model.rows.length; h++) {
        const i = model.spot[h]
        if (model.start[h] !== i) changed++
        if (model.g[h] === 0) b[i]++
        else if (model.g[h] < 5) t[i]++
        else if (model.g[h] === 5) p[i]++
      }
      simulation.push([
        seed,
        mixed ? 'mixed' : 'prior',
        taxis,
        minute,
        pearson(b, observed.B),
        pearson(t, observed.T),
        model.hops,
        changed,
        model.tracer.reduce((x, y) => x + y, 0),
        model.rows.length,
        crowding,
        label,
        Math.max(...model.density),
        pearson(
          b.map((x, i) => (x + p[i]) / (model.density[i] || 1)),
          observed.B,
        ),
        pearson(
          t.map((x, i) => x / (model.density[i] || 1)),
          observed.T,
        ),
      ])
    }
  }
}
const site = cells.categories.site.map((site, j) => ({
  site,
  n: cells.rows.filter((r) => r[2] === j).length,
}))
const summary = {
  human: {
    rows: cells.rows.length,
    types: cells.types.length,
    donors: cells.categories.donor.length,
    site,
    linked: cells.rows.filter((r) => r[6] >= 0).length,
  },
  geometry: s.geometry,
  flow: { input: flow.incoming, output: flow.outgoing, residual: flow.error },
  mouse: {
    panel: single.genes.length,
    rows: single.rows.length,
    correct,
    total,
    assignable,
    accuracy: correct / total,
    confusion: sc,
    spatialExcluded: ['Ms4a1', 'Cd3e'],
    comparison,
  },
}
write('audit.json', JSON.stringify(summary, null, 2) + '\n')
write('release.csv', csv(simulation))
console.log('Broad B/T', correct, total, summary.mouse.accuracy, comparison)
console.log(
  'Six hours',
  simulation.filter((r) => r[3] === 360).map((r) => r.slice(0, 6)),
)
