import test from 'node:test'
import assert from 'node:assert/strict'
import { cells } from '../v14/model.js'
import { LocalNode } from '../v15/model.js'
import { summary } from '../v17/maintenance.js'
const make = (opts = {}) =>
  new LocalNode(cells, {
    whole: true,
    traffic: true,
    physiology: true,
    site: 1,
    seed: 301,
    ...opts,
  })
const sum = (a) => a.reduce((x, y) => x + y, 0)
const close = (x, y) => assert.ok(Math.abs(x - y) < 1e-8, x + ' vs ' + y)
test('HEV geometry uses lumen radius and blood speed independently of lymph flow', () => {
  const m = make({ rate: 0 })
  const p = m.physiology
  assert.equal(p.geometry.paths, 20)
  assert.equal(p.blood, 2200)
  assert.deepEqual(summary.blood, {
    count: 3569,
    p5: 1300,
    p25: 1800,
    p50: 2200,
    p75: 2700,
    p95: 3500,
  })
  close(p.A, 2 * Math.PI * 0.02 * p.geometry.length * 32)
  close(p.Q, 20 * 32 * Math.PI * 0.02 ** 2 * 60)
  const { flux, wall, A, Q } = p
  close(wall, 1 - Math.exp(-A / Q))
  m.active = 10
  p.updateFlow(m)
  close(p.flux, flux)
  p.bloodFlow = 2
  p.updateFlow(m)
  close(p.flux, 2 * flux)
  close(p.A, A)
  assert.ok(p.wall < wall && p.flux * p.wall > flux * wall)
  p.area = 2
  p.updateFlow(m)
  close(p.wall, wall)
  p.blood *= 0.5
  p.updateFlow(m)
  close(p.flux, flux)
})
test('Zero concentration, perfusion or wall area prevents HEV entries without closing lymphatics', () => {
  for (const k of ['blood', 'bloodFlow', 'area']) {
    const m = make({ [k]: 0 })
    const p = m.physiology
    close(p.wall * p.flux, 0)
    for (let i = 0; i < 1000; i++) m.recruit()
    assert.equal(m.counters.entered, m.counters.byPath[5])
    assert.equal(sum(m.traffic.events.map((e) => e.presented)), 0)
    assert.ok(m.open && sum(m.traffic.access) > 0)
    if (k === 'area') assert.ok(sum(p.delivered) > 0)
  }
})
test('Human assays seed mutable fields once and open system bookkeeping balances by seed', () => {
  const a = make(),
    b = make()
  assert.equal(summary.fields.fdc.length, 3991)
  assert.notEqual(a.physiology.x.fdc, b.physiology.x.fdc)
  a.start.fill(-1)
  a.advance(15)
  b.advance(15)
  assert.deepEqual(a.density, b.density)
  assert.deepEqual(a.physiology.report(), b.physiology.report())
  assert.notDeepEqual(Array.from(a.physiology.x.fdc), summary.fields.fdc)
  for (const values of Object.values(a.physiology.x))
    assert.ok(values.every((x) => x >= 0 && x <= 1))
  assert.equal(a.active, a.initial + a.counters.entered - a.counters.deaths - a.counters.exited)
  assert.equal(sum(a.density), a.active)
  assert.equal(a.physiology.divisions, 0)
  assert.throws(() => make({ free: false }), /released/)
  assert.throws(() => make({ blood: -1 }), /Invalid/)
  assert.throws(() => make({ packing: 0 }), /Invalid/)
})
test('Tfh support requires current helpers. S1PR2 changes motility separately from S1PR1', () => {
  const m = make()
  const p = m.physiology
  const i = 0
  m.traffic.tissue[i] = 0.2
  m.mesh.help[i] = 0
  close(p.help(m, i), 0)
  m.mesh.help[i] = 0.7
  assert.ok(p.help(m, i) > 0)
  assert.equal(p.motility(m, i, 'Naive'), 1)
  const initial = p.motility(m, i, 'GC')
  const response = m.traffic.competence(m, 0)
  p.s1pr2 = 0
  assert.ok(p.motility(m, i, 'GC') > initial)
  assert.equal(p.restraint(m, i, 'Tfh'), 0)
  close(m.traffic.competence(m, 0), response)
  p.tfh = 0
  close(p.motility(m, i, 'GC'), 1)
  close(p.help(m, i), 0)
})
test('Local division requires the optional depot and preserves origin without counting an HEV event', () => {
  const data = {
    ...cells,
    types: ['B', 'CD4', 'B', 'CD4'],
    states: ['GC', 'Tfh', 'Naive', 'Naive'],
    categories: { ...cells.categories, type: ['GC B', 'Tfh', 'B', 'CD4'] },
    rows: [
      [0, 0, 0],
      [1, 0, 0],
      [2, 0, 0],
      [3, 0, 0],
    ],
  }
  const m = make()
  const node = new LocalNode(data, { whole: true, traffic: true, physiology: true, depot: 1 })
  const p = node.physiology,
    i = node.spot[0]
  assert.deepEqual(
    p.pools.map((a) => a.length),
    [1, 1, 0],
  )
  assert.equal(
    m.physiology.store.some((v) => v > 0),
    false,
  )
  node.minute = 360
  node.mesh.help[i] = 1
  const draws = [0.5, 0]
  p.selection = () => draws.shift()
  p.select(node, 0, i)
  assert.equal(p.divisions, 1)
  assert.equal(node.active, 5)
  assert.equal(node.counters.entered, 0)
  assert.equal(node.path[4], 6)
  assert.equal(node.spot[4], i)
  assert.deepEqual(node.xy.slice(12, 15), node.xy.slice(0, 3))
  assert.equal(sum(node.density), node.active)
})
