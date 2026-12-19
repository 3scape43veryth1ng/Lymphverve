import test from 'node:test'
import assert from 'node:assert/strict'
import fs from 'node:fs'
import { Human, cells, s, states, observed, flow, transport, validate } from '../v14/model.js'
import { transfer, estimate, bridge, transferCSV } from '../v14/transfer.js'
import { parseText } from '../atlas/data.js'
test('Human LN roster preserves study annotations, donor sites and clone coverage', () => {
  assert.equal(cells.rows.length, 53275)
  assert.equal(cells.total, 503886)
  assert.equal(cells.types.length, 29)
  assert.deepEqual(
    cells.categories.site.map((_, j) => cells.rows.filter((r) => r[2] === j).length),
    [8683, 4700, 39892],
  )
  assert.equal(cells.rows.filter((r) => r[6] >= 0).length, 1349)
  assert.equal(cells.types[cells.categories.type.indexOf('mast cell')], 'Myeloid')
  const a = new Human(cells, { site: 1 })
  assert.equal(a.rows.length, 4700)
  assert.ok(a.rows.every((i) => cells.rows[i][2] === 1))
  assert.throws(() => new Human(cells, { donor: 0, site: 1 }), /No cells/)
})
test('Spatial joins align barcodes, spot markers, state profiles and region labels', () => {
  assert.equal(s.xy.length, 3991)
  assert.equal(new Set(s.barcodes).size, 3991)
  assert.ok(s.regions.every((i) => s.names[i]))
  assert.ok(s.clusters.every((i) => s.means[i]?.length === 26))
  assert.equal(s.abundance.length, s.xy.length)
  assert.ok(s.abundance.every((a) => a.length === 34 && a.every((v) => v >= 0)))
  assert.equal(s.geometry.gc_labels, 368)
  assert.ok(s.geometry.gc_auc > 0.94 && s.geometry.gc_auc > s.geometry.b_auc)
  assert.equal(s.geometry.edges, 11561)
  assert.ok(observed.GC.every((v, i) => v >= 0 && observed.B[i] >= v))
  for (const p of Object.values(states)) {
    assert.equal(p.pt[p.profiles.index.findIndex((k) => k.endsWith('naive'))], 0)
    assert.ok(p.pt.every((v) => v >= 0 && v <= 1))
  }
})
test('Graph pressure balances exchange and upwind tracer conserves mass without sinks', () => {
  assert.ok(Math.abs(flow.incoming - flow.outgoing) / flow.incoming < 1e-6)
  assert.ok(flow.p.every((p) => p > 0 && p < 1))
  const f = new Float64Array(s.xy.length),
    tmp = f.slice()
  f[0] = 1
  for (let i = 0; i < 50; i++) transport(f, tmp, 2, null, 0, false)
  assert.ok(f.every((v) => v >= 0) && f[0] < 0.9)
  assert.ok(Math.abs(f.reduce((x, y) => x + y) - 1) < 1e-10)
  transport(f, tmp, 2)
  assert.ok(f.reduce((x, y) => x + y) < 1)
})
test('A fixed seed replays motion. Location labels are readouts only.', () => {
  const m = new Human(cells, { site: 0 }),
    other = new Human(cells, { site: 0 }),
    m2 = new Human(cells, { site: 0, seed: 302 })
  assert.notDeepEqual(m.spot, m2.spot)
  const original = s.regions.slice()
  try {
    s.regions.fill(0)
    m.advance(8)
  } finally {
    s.regions.splice(0, s.regions.length, ...original)
  }
  other.advance(8)
  assert.deepEqual(m.xy, other.xy)
  assert.notDeepEqual(m.xy, m.origin)
  assert.equal(
    m.density.reduce((x, y) => x + y),
    8683,
  )
  assert.ok(m.fields.every((f) => f.every((x) => Number.isFinite(x) && x >= 0)))
  for (let h = 0; h < m.rows.length; h++) {
    const [x, y, z] = s.xy[m.spot[h]]
    assert.ok(Math.hypot(x - m.xy[h * 3], y - m.xy[h * 3 + 1]) <= 60.01)
    assert.ok(Math.abs(m.xy[h * 3 + 2]) <= z + 0.01)
  }
})
test('Mixed placement breaks the spatial assignment while preserving cell identities', () => {
  const a = new Human(),
    b = new Human(cells, { mixed: true })
  const mean = (m) =>
    m.g.reduce((sum, g, h) => sum + (g === 0 ? observed.B[m.spot[h]] : 0), 0) / m.counts[0]
  assert.deepEqual(a.rows, b.rows)
  assert.ok(mean(a) > mean(b) + 0.025)
  const d = new Human(cells, { taxis: 0 })
  assert.deepEqual(d.xy, a.xy)
  a.advance(2)
  d.advance(2)
  assert.notDeepEqual(d.xy, a.xy)
})
test('External human files have distinct measured values, missingness and contextual scores', () => {
  const d = {
    format: 'Lymphverve-human-1',
    collection: 'Local',
    categories: { type: ['naive B cell'], donor: ['D1'], method: ['10x'], site: ['lymph node'] },
    types: ['B'],
    states: ['Naive'],
    rows: [[0, 0, 0, 0, 18, 8, -1]],
    genes: ['CD19', 'CD79A', 'CXCR5', 'CCR7', 'CD3E', 'BCL6', 'TCF7', 'CXCR4'],
    pt: [null],
    expression: [[1, 2, 3, 4, 5, 6, 7, 8]],
    units: 'log1p CP10K',
  }
  const m = new Human(validate(d))
  assert.equal(m.info(0).pt, null)
  assert.equal(m.info(0).context, 0)
  assert.throws(() => validate({ ...d, expression: [[1]] }))
  assert.throws(() => validate({ ...d, pt: [1.4] }))
  assert.throws(() => validate({ ...d, rows: [[7, 0, 0, 0, 1, 2, 3]] }))
})
test('One-to-one species transfer preserves coordinates and withholds low-support estimates', () => {
  for (const k of ['genes', 'mouse', 'hid', 'mid']) assert.equal(new Set(bridge[k]).size, 598)
  const data = transfer(fs.readFileSync('atlas/examples/visium_pbs.csv', 'utf8'))
  assert.equal(data.rows.length, 369)
  assert.equal(data.genes.length, 28)
  assert.deepEqual([data.rows[0].x, data.rows[0].y], [3030, 1926])
  assert.ok(estimate(data.rows[0], bridge.genes.indexOf('MS4A1')) > 0)
  const a = transfer('id,total,Cd19,Cd79a,Ms4a1,Cd3d,Cd3e\n=foo,1,1,0,0,0,0')
  assert.equal(estimate(a.rows[0], 0), null)
  assert.equal(parseText(transferCSV(a)).rows[0][0], "'=foo")
  assert.throws(() => transfer('id,total,Cd19\nfoo,2,1'))
  assert.throws(() => transfer('id,total,Cd19,Cd79a,Ms4a1,Cd3d,Cd3e\nfoo,2,1,1,1,0,0'))
})
test('Mouse projections are independent of annotations and excluded marker values', () => {
  const rows = 'id,total,Cd19,Cd79a,Ms4a1,Cd3d,Cd3e,Cd79b,cell_type\nx,20,1,4,2,0,1,3,B'
  const read = (x) => transfer(x, { exclude: ['Ms4a1'] }).rows[0]
  const a = read(rows),
    b = read(rows.replace('4,2', '4,7').replace(',B', ',T'))
  assert.deepEqual(a.weights, b.weights)
  assert.equal(a.match, 0)
})
