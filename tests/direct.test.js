import test from 'node:test'
import assert from 'node:assert/strict'
import { cells, validate } from '../v14/model.js'
import { LocalNode } from '../v15/model.js'
import { SignalInputs, markerInput } from '../v18/signals.js'

// Small schema fixture, used only for software invariants.
function fixture() {
  const states = ['Naive', 'GC', 'Tfr', 'Tfh', 'TRC', 'FDC', 'MRC', 'CRC', 'PRC']
  const genes = ['CXCR5', 'CCR7', 'FOXP3', 'S1PR2', 'IL7', 'CXCL13', 'CTLA4', 'ICOS', 'LTB']
  return {
    format: 'Lymphverve-human-1',
    collection: 'Unit fixture',
    units: 'log1p CP10K',
    direct: true,
    sha256: 'd'.repeat(64),
    total: 30,
    sourceRows: states.map((_, i) => i * 2),
    categories: { type: states, donor: ['D1'], site: ['LN'], method: ['fixture'] },
    types: ['B', 'B', 'Treg', 'CD4', ...Array(5).fill('Stroma')],
    states,
    spatialTypes: [null, null, 'T_TfR', 'T_CD4+_TfH', null, 'FDC', null, null, null],
    rows: states.map((_, t) => [t, 0, 0, 0, 130, 10, -1]),
    genes,
    expression: states.map((_, i) => genes.map((_, j) => (i === j ? 2 : 0.1))),
    pt: [0, 1, 0.5, 0.7, ...Array(5).fill(null)],
    uncertainty: states.map(() => null),
    links: [
      [0, 1],
      [2, 3],
    ],
  }
}
const settings = { whole: true, free: true, traffic: true, physiology: true }
test('Direct RNA rejects repeated source rows, foreign edges, malformed markers and reference reuse', () => {
  const d = fixture()
  assert.equal(validate(d), d)
  for (const mutate of [
    (a) => (a.sourceRows[1] = a.sourceRows[0]),
    (a) => (a.sourceRows[0] = a.total),
    (a) => a.expression[0].pop(),
    (a) => a.links.push([0, 3]),
    (a) => a.links.push([0, 4]),
    (a) => a.links.push([0, 12]),
    (a) => (a.spatialTypes[0] = 'missing'),
    (a) => (a.uncertainty[7] = 0.1),
  ]) {
    const copy = structuredClone(d)
    mutate(copy)
    assert.throws(() => validate(copy))
  }
  assert.throws(() => new LocalNode(cells, { reference: d }), /template/)
})
test('A new arrival and a daughter have no borrowed RNA, original row or donor', () => {
  const d = validate(fixture()),
    m = new LocalNode(d, settings)
  assert.deepEqual(
    Array.from(m.rna.slice(0, m.initial)),
    d.rows.map((_, i) => i),
  )
  assert.equal(m.info(1).h5adRow, 2)
  assert.ok(
    m.physiology.pools.flat().every(([i]) => !['Tfr', 'Tfh', 'GC'].includes(d.states[m.type[i]])),
  )
  m.traffic.admit = () => true
  m.emit(3, 0)
  m.physiology.divide(m, 1, m.spot[1])
  assert.equal(m.active, m.initial + 2)
  for (const h of [m.initial, m.initial + 1]) {
    assert.equal(m.rna[h], -1)
    assert.equal(m.rows[h], null)
    assert.equal(m.info(h).record, null)
    assert.equal(m.info(h).row[1], -1)
    assert.equal(m.info(h).h5adRow, null)
    assert.equal(m.info(h).estimatedPt, null)
    assert.equal(m.estimate(h, 'CXCR5'), null)
  }
  assert.equal(m.info(m.initial + 1).state, 'GC')
  assert.ok(m.log.every((row) => row.at(-1) === ''))
})
test('Measured marker input modulates only a live local source and cannot create a cell', () => {
  const inputs = new SignalInputs(2)
  inputs.accumulate(
    0,
    markerInput('Tfr', () => 0.5),
  )
  inputs.accumulate(
    0,
    markerInput('TRC', () => 0.5),
  )
  inputs.accumulate(
    0,
    markerInput('FDC', () => null),
  )
  assert.ok(inputs.goal('help', 0, 0.5) < 0.5)
  assert.ok(inputs.goal('trc', 0, 0.5) > 0.5)
  assert.equal(inputs.goal('fdc', 0, 0.5), 0.5)
  assert.equal(inputs.goal('trc', 1, 0.5), 0.5)
  inputs.reset()
  assert.equal(inputs.goal('help', 0, 0.5), 0.5)
  const d = validate(fixture()),
    m = new LocalNode(d, settings)
  const fixed = structuredClone(d.expression)
  assert.ok(m.physiology.inputs.signals.reg[m.spot[2]] > 0)
  m.advance(20)
  assert.deepEqual(d.expression, fixed)
  assert.equal(m.profile(4).pt, null)
  assert.equal(m.rna[0], 0)
})

test('Metadata mode has no RNA and a new agent gets no original donor identity', () => {
  const m = new LocalNode(cells, { uniqueRows: true })
  assert.equal(m.ref, null)
  assert.ok(m.rna.slice(0, m.initial).every((k) => k === -1))
  m.emit(1, m.supply[1][0])
  assert.equal(m.info(m.initial).record, null)
  assert.equal(m.info(m.initial).row[1], -1)
})
