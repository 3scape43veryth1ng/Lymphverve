import test from 'node:test'
import assert from 'node:assert/strict'
import fs from 'node:fs'
import { LocalNode, maps, readRNA } from '../v15/model.js'
import { advect, develop } from '../v15/fields.js'
import { cells, s, validate } from '../v14/model.js'

const sum = (x) => x.reduce((a, b) => a + b, 0)
const n = s.xy.length
const inputs = 'private/v15/payload.json'
const runStudy = fs.existsSync(inputs)
const small = () => ({
  types: ['B', 'CD4', 'DC'],
  states: ['Naive', 'Naive', 'Unspecified'],
  categories: { type: ['B_naive', 'T_CD4+_naive', 'DC_CCR7+'] },
  rows: [[0], [0], [1], [1], [1], [2]],
  genes: ['CCR7', 'LTB', 'CD69', 'SELL'],
  expression: [
    [1, 0, 0, 1],
    [0, 1, 2, 0],
    [0, 0, 0, 1],
    [2, 1, 0, 1],
    [0, 0, 0, 0],
    [1, 1, 1, 0],
  ],
  pt: [0.1, 0.9, 0.1, 0.9, null, null],
})
test('Visium priors preserve spatial contrast and hydraulic closure', () => {
  assert.equal(maps.fields.length, 13)
  for (const field of maps.fields) {
    assert.equal(field.length, n)
    assert.ok(field.every((v) => v >= 0 && v <= 1))
    assert.ok(field.filter((v) => v === 1).length <= Math.ceil(0.011 * n))
    assert.ok(Math.max(...field) - Math.min(...field) > 0.15)
  }
  const { audit, pressure, amplitude, forward, back, loss } = maps.fluid
  assert.ok(Math.abs(audit.inlet - audit.blood - audit.lymph) < 1e-9)
  assert.ok(audit.rimLinks > 0 && audit.rimLinks < s.edges.length)
  assert.ok(audit.steadyResidual < 1e-9 && audit.harmonicResidual < 1e-9)
  assert.ok(audit.bloodToTissueSites > 0 && audit.bloodToTissueSites < n)
  assert.ok(audit.maxCFL < 1 && audit.periodSeconds === 2)
  assert.ok(pressure.every((p) => p > 0 && p < 1))
  assert.ok(amplitude.some((p) => p > 0))
  assert.ok([forward, back].every((f) => f.length === s.edges.length && f.every((q) => q >= 0)))
  const outgoing = loss.map((k) => 0.018 + 2 * k)
  s.edges.forEach(([i, j], e) => {
    outgoing[i] += 0.024 + 2 * forward[e]
    outgoing[j] += 0.024 + 2 * back[e]
  })
  assert.ok(Math.abs(Math.max(...outgoing) - audit.maxCFL) < 1e-8)
})
test('Two-way transport conserves an inert pulse including absorption at the largest flow multiplier', () => {
  for (const open of [true, false]) {
    const f = new Float64Array(n),
      d = f.slice()
    f[1170] = 1
    let loss = 0
    for (let k = 0; k < 120; k++) loss += advect(f, d, maps.fluid, 2, null, 0, open)
    assert.ok(f.every((v) => v >= 0 && v <= 1))
    assert.ok(Math.abs(sum(f) + loss - 1) < 1e-12)
    assert.equal(loss > 0, open)
    assert.throws(() => advect(f, d, maps.fluid, 3, null, 0), /flow rate/)
  }
})
test('Recruitment copies a template into a distinct agent and preserves all active counts after resizing', () => {
  const m = new LocalNode(small())
  for (let i = 0; i < 400; i++) m.emit(3, 0)
  assert.equal(m.active, 406)
  assert.equal(m.info(405).refId, 0)
  assert.equal(m.info(405).record, 0)
  assert.equal(m.info(405).agent, 405)
  assert.equal(m.path[405], 3)
  m.remove(4)
  m.remove(7, true)
  assert.throws(() => m.remove(7), /Repeated/)
  const p = m.info(4).position
  m.advance(5)
  assert.deepEqual(m.info(4).position, p)
  assert.equal(m.active, m.initial + m.counters.entered - m.counters.exited - m.counters.deaths)
  assert.equal(sum(m.density), m.active)
  assert.equal(sum(m.alive), m.active)
  assert.equal(sum(m.counts), m.active)
  assert.equal(
    new Set(m.log.filter((a) => a[2] === 'entry').map((a) => a[1])).size,
    m.counters.entered,
  )
  assert.ok(m.density.every((k) => k >= 0))
})
test('Entry candidates separate early T, B and DC sources, and respond to a local cue', () => {
  const m = new LocalNode(small())
  assert.deepEqual(m.supply[2], [2, 3, 4])
  assert.deepEqual(m.supply[3], [0, 1])
  assert.deepEqual(m.supply[5], [5])
  const x = m.entryScale
  m.fields[2].fill(0)
  m.refreshEntry()
  assert.ok(m.entryScale < x)
  m.inflow = 0
  for (let i = 0; i < 100; i++) m.recruit()
  assert.equal(m.counters.entered, 0)
})
test('Dynamic coupling deforms a scaffold while a frozen control retains its links', () => {
  const a = new LocalNode(cells, { site: 1, seed: 302, open: false }),
    b = new LocalNode(cells, { site: 1, seed: 302, open: false, dynamic: false })
  assert.deepEqual(a.xy, b.xy)
  for (const m of [a, b]) {
    m.advance(13)
    assert.equal(m.log.length, 0)
    assert.equal(m.active, 4700)
    assert.equal(sum(m.density), 4700)
    assert.equal(sum(m.mesh.enabled), s.edges.length - m.mesh.inactive)
  }
  assert.ok(a.mesh.changes > 0 && a.mesh.strain.some((x) => x > 0))
  assert.ok(a.mesh.retired + a.mesh.renewed > 0)
  assert.ok(b.mesh.displacement.every((x) => x.every((v) => v === 0)))
  assert.equal(b.mesh.changes, 0)
  assert.equal(a.info(0).rnaPt, null)
})
test('Finite DC access limits concurrent contacts and signal requires an applied cue', () => {
  for (const cue of [0, 1]) {
    const m = new LocalNode(small(), { slots: 1, stimulation: cue })
    m.xy.fill(0)
    m.spot.fill(0)
    m.occupancy()
    m.contactRng = () => 0.01
    m.contacts()
    assert.equal(m.counters.contacts, 1)
    assert.ok(m.counters.blocked > 0)
    assert.equal(m.dcLoad.get(5), 1)
    assert.equal(
      m.signal.some((x) => x > 0),
      !!cue,
    )
  }
})
test('Rooted RNA coordinates, reference observations and modeled values remain distinct', () => {
  const d = small(),
    a = new LocalNode(d, { seed: 301 }),
    b = new LocalNode(d, { seed: 301 })
  const before = JSON.stringify(d)
  a.advance(25)
  b.advance(25)
  assert.deepEqual(a.xy, b.xy)
  assert.deepEqual(a.log, b.log)
  assert.equal(a.info(4).estimatedPt, null)
  assert.equal(a.estimate(3, 'MISSING'), null)
  assert.equal(a.pred[0], 1)
  assert.equal(a.estimate(0, 'CCR7').observed.value, 1)
  assert.ok(a.estimate(0, 'CCR7').predicted <= 1)
  assert.equal(JSON.stringify(d), before)
  const fake = {
    ...d,
    rows: [[0, 0, 0, 0, 100]],
    observed: { symbols: ['A', 'B', 'C'], ptr: [0, 2], index: [0, 2], counts: [7, 22] },
  }
  assert.equal(readRNA(fake, 0, 'B').count, 0)
  assert.equal(readRNA(fake, 0, 'C').value, Math.log1p(2200))
  assert.equal(readRNA(fake, 0, 'absent'), null)
})
test(
  'Local study bundle preserves raw counts, graph support and section indexing',
  { skip: !runStudy },
  () => {
    const { cells: r, spots } = JSON.parse(fs.readFileSync(inputs))
    validate(r)
    assert.equal(r.rows.length, 225)
    assert.equal(r.observed.symbols.length, 10237)
    assert.equal(sum(r.observed.counts), 931448)
    assert.equal(r.pt.filter((x) => x !== null).length, 93)
    assert.equal(r.links.length, 341)
    for (const [i, j] of r.links) {
      assert.ok(i < j && r.pt[i] !== null && r.pt[j] !== null)
      assert.equal(r.types[r.rows[i][0]], r.types[r.rows[j][0]])
    }
    for (const [j, g] of r.genes.entries())
      for (let id = 0; id < r.rows.length; id++)
        assert.ok(Math.abs(readRNA(r, id, g).value - r.expression[id][j]) < 0.000006)
    const m = new LocalNode(r, { open: false })
    assert.equal(m.measured, true)
    m.advance(10)
    assert.ok(m.rows.every((row, h) => m.rna[h] === row))
    assert.ok(m.rows.some((row, h) => m.mix(h) > 0))
    assert.equal(spots.raw.length, n)
    assert.deepEqual(develop(spots), maps)
    const transfer = new LocalNode(cells, { reference: r })
    assert.equal(transfer.measured, false)
    assert.ok(transfer.rows.some((_, h) => transfer.rna[h] === -1))
    for (let h = 0; h < transfer.initial; h++)
      if (transfer.rna[h] >= 0) assert.equal(transfer.profile(h).group, transfer.info(h).group)
  },
)
