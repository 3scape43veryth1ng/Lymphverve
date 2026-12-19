import { withArchive } from './fixture.js'
import { test } from 'node:test'
import assert from 'node:assert/strict'
import { Simulation as Old } from '../follicle/live.js'
import { Simulation, grid } from '../interaction/live.js'
import { snapshot, readInput, validate } from '../interaction/io.js'
import { arms } from '../interaction/arms.js'
import { readFileSync } from 'node:fs'
function run(s, n) {
  for (let j = 0; j < n; j++) s.step()
  return s
}
function model(cfg = {}) {
  const s = new Simulation({ entry: 0, egress: 0, noise: 0, dp: 0, ...cfg }, [
    { t: 0, x: 0, y: 0, z: 0 },
    { t: 1, x: 9.6, y: 0, z: 0 },
  ])
  const [t, b] = s.cells
  t.tag = 1
  t.effector = false
  b.tag = 1
  s.net.pair()
  return s
}
test('No type zones or preassigned pairs. Same locations and legacy benchmark', () => {
  const v = new Simulation({ ...arms.reference, n: 1250 }),
    old = new Old({ n: 1250 })
  assert.deepEqual(
    v.cells.map((c) => [c.x, c.y, c.z, c.t]),
    old.cells.map((c) => [c.x, c.y, c.z, c.t]),
  )
  run(v, 45)
  run(old, 45)
  assert.deepEqual(
    v.cells.map((c) => [c.x, c.y, c.z, c.t]),
    old.cells.map((c) => [c.x, c.y, c.z, c.t]),
  )
  assert.equal(v.net.active.length, 0)
})
test('Correlated T-B motion requires contact, matching identity and recognition', () => {
  const s = model()
  assert.equal(s.net.active.length, 1)
  run(s, 14)
  assert.equal(s.net.helped, 0)
  run(s, 7)
  const [t, b] = s.cells
  assert.ok(t.icos > 0 && b.cd40 > 0 && b.il21 > 0 && b.help > 0)
  assert.equal(b.partner, t)
  assert.equal(t.partner, b)
  assert.equal(s.net.helped, 1)
  assert.ok(Math.hypot(t.x - b.x, t.y - b.y, t.z - b.z) < t.rad + b.rad + 2.5)
  s.set('cognate', 0)
  assert.equal(t.partner, null)
  assert.equal(s.net.active.length, 0)
  const next = model({ cognate: 0 })
  next.cells[1].tag = 2
  next.set('cognate', 1)
  run(next, 24)
  assert.equal(next.net.boundTotal, 0)
  assert.equal(next.net.helped, 0)
  const separated = model({ cognate: 0 })
  separated.cells[1].x = 35
  separated.set('cognate', 1)
  separated.forces()
  separated.net.pair()
  assert.equal(separated.net.boundTotal, 0)
})
test('Distinct CD40, IL-21 and ICOS channels', () => {
  const s = run(model({ cd40: 0 }), 19),
    v = run(model({ il21: 0 }), 19),
    i = run(model({ icos: 0 }), 19)
  assert.equal(s.cells[1].cd40, 0)
  assert.ok(s.cells[1].il21 > 0)
  assert.equal(v.cells[1].il21, 0)
  assert.ok(v.cells[1].cd40 > 0)
  assert.equal(i.cells[0].icos, 0)
  assert.ok(i.cells[1].cd40 > 0)
  assert.equal(s.net.helped + v.net.helped, 0)
})
test('A B cell on a process contributes once to two nodes, distant neighbors contribute nothing', () => {
  const s = new Simulation({}, [
    { t: 5, x: -39, y: 0, z: 0 },
    { t: 5, x: 39, y: 0, z: 0 },
    { t: 1, x: 0, y: 6, z: 0 },
    { t: 1, x: 0, y: 20, z: 0 },
  ])
  s.net.sampleLT()
  const b = s.cells[2]
  assert.equal(s.net.contacts, 1)
  assert.ok(Math.abs(s.nodes[0].directLT + s.nodes[1].directLT - (0.66 + 1.45 * b.recept[1])) < 1e-10)
  assert.equal(s.nodes[0].directLT, s.nodes[1].directLT)
  assert.equal(s.cells[3].owner, null)
})
test('BAFF and IL7 signal in separate populations, survival is not inferred as cell death', () => {
  const v = run(new Simulation({ n: 800, baff: 0, egress: 0, entry: 0 }), 26)
  const s = run(new Simulation({ n: 800, il7: 0, egress: 0, entry: 0 }), 26)
  assert.ok(v.net.metrics().IL7R > 0 && s.net.metrics().BAFFR > 0)
  assert.equal(s.net.metrics().IL7R, 0)
  assert.equal(v.net.metrics().BAFFR, 0)
  assert.equal(v.cells.length, 800)
  assert.deepEqual(
    v.cells.map((c) => c.x),
    s.cells.map((c) => c.x),
  )
})
test('Slow lymphatic response changes permeability only in lymphatic voxels and respects mass balance', () => {
  const s = run(new Simulation({ n: 750 }), 61)
  assert.ok(s.net.lymph.some((i) => s.net.mult[i] !== 1))
  assert.ok(grid.active.every((i) => grid.region[i] === 1 || grid.exit[i] || s.net.mult[i] === 1))
  assert.ok(s.hyd.err < 1e-5)
  assert.ok(Math.abs(s.hyd.influx - s.hyd.outflux - s.hyd.absorbed) < 0.1)
  s.set('remodelLV', 0)
  assert.ok(s.net.mult.every((x) => x === 1))
  const t = run(new Simulation({ n: 300, dp: 35, k: 16, diff: 2, mu: 0.6, airway2: 1, airway17: 1 }), 65)
  assert.ok(t.net.chem.every((f) => f.every((y) => Number.isFinite(y) && y >= 0)))
})
test('Input validation and cell snapshots with partner IDs', () => {
  const s = run(model(), 20)
  assert.equal(readInput(snapshot(s)).custom.length, 2)
  assert.equal(
    new Set(
      snapshot(s)
        .split('\n')
        .map((r) => r.split(',').length),
    ).size,
    1,
  )
  assert.throws(() => validate({ primed: 2 }))
  assert.throws(() => readInput('{"version":3,"config":{}}'))
})
withArchive('interaction/runs/end.csv')('The distributed batch matches 16 three-seed arms', () => {
  const f = readFileSync(new URL('../interaction/runs/end.csv', import.meta.url), 'utf8')
    .trim()
    .split(/\r?\n/)
  assert.equal(f.length, 49)
  const h = f.shift().split(',')
  for (const k of Object.keys(arms)) {
    const rows = f.filter((row) => row.startsWith(k + ',')).map((row) => row.split(','))
    assert.equal(rows.length, 3)
    if (k === 'naive' || k === 'noTCR') assert.ok(rows.every((r) => +r[h.indexOf('formed')] === 0))
  }
})
withArchive('interaction/runs/end.csv')('All 69 endpoints are unique and match the contact logs', () => {
  const read = (name) => {
    const [h, ...rows] = readFileSync(
      new URL('../interaction/runs/' + name + '.csv', import.meta.url),
      'utf8',
    )
      .trim()
      .split(/\r?\n/)
    const keys = h.split(',')
    return rows.map((r) => Object.fromEntries(r.split(',').map((v, i) => [keys[i], i === 0 ? v : +v])))
  }
  const rows = read('results')
  assert.equal(rows.length, 69)
  assert.equal(new Set(rows.map((x) => x.arm + ',' + x.seed)).size, 69)
  assert.equal(read('sensitivity').length, 22)
  const records = [...read('pairs'), ...read('extra_pairs'), ...read('short_pairs')]
  for (const r of rows) {
    const a = records.filter((v) => v.arm === r.arm && v.seed === r.seed)
    assert.equal(r.time, 1200)
    assert.equal(r.formed, a.length)
    assert.equal(r.paired, a.filter((v) => !v.ended).length)
    assert.equal(r.over600, a.filter((v) => v.duration_s >= 600).length)
    assert.equal(r.helped, new Set(a.filter((v) => v.help_s > 0).map((v) => v.b_id)).size)
    assert.ok(Math.abs(a.reduce((s, v) => s + v.duration_s, 0) - r.minutes * 60) < 1e-6)
    assert.ok(r.count === 4000 + r.entry - r.exit && r.balance < 1e-5)
  }
})
