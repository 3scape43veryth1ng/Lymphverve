import { test } from 'node:test'
import assert from 'node:assert/strict'
import { Maintenance, check, config } from '../v12/engine.js'
import { genes, lymphocyte, volumes } from '../v12/cells.js'
import { observer } from '../v12/observer.js'
import { screen } from '../v12/analysis.js'
import { Random } from '../mouse/simulation.js'
import { model } from '../v10/engine.js'

test('both solvers share a time-zero tissue, with no spatial template in the long-run dynamics', () => {
  const x = new Maintenance({ F: 301, M: 401, traffic: 402 })
  const full = model({
    homeostasis: true,
    bankF: 301,
    bankP: 301,
    seed: 301,
    motionSeed: 401,
    trafficSeed: 402,
    anatomicalStart: true,
  })
  const snap = x.snapshot(),
    initial = full.cells.filter((a) => a.t < 2)
  for (const [i, q] of snap.rows.entries()) {
    const p = x.slots[q[2]],
      a = initial[i]
    assert.deepEqual([q[0], q[1], p.x, p.y, p.z], [a.uid, a.t, a.x, a.y, a.z])
  }
  assert.ok(!('pattern' in x.cfg))
  assert.ok(x.slots.every((p) => !('zone' in p) && !('score' in p) && !('target' in p)))
  assert.equal(observer(x)(x).tissue70_candidates, 3)
  assert.throws(() => model({ anatomicalStart: true, mode: 'emergence' }, {}, {}, {}, {}))
})
test('the same resident identities and placement can cross four FRC banks', () => {
  const a = new Maintenance({ F: 301, pattern: 'mixed' }),
    b = new Maintenance({ F: 304, pattern: 'mixed' })
  assert.notDeepEqual(a.geometry().nodes, b.geometry().nodes)
  assert.deepEqual(
    a.occ.filter(Boolean).map((_, i) => a.slots[i].x),
    b.occ.filter(Boolean).map((_, i) => b.slots[i].x),
  )
  assert.equal(observer(b)(b).tissue70_candidates, 0)
  assert.equal(a.nodes.filter((n) => n.fdc >= 0.5).length, 0)
})
test('cytokine survival, maturation and trafficking have distinct accounting', () => {
  const m = new Maintenance({
    F: 303,
    pattern: 'mixed',
    pnad: 0,
    il7: 0,
    baff: 0,
    thymus: 0,
    marrow: 0,
  })
  const first = m.census()
  for (let j = 0; j < 70; j++) m.step()
  const r = m.census()
  check(r, first)
  assert.equal(r.admitT + r.admitB + r.matureT + r.matureB, 0)
  assert.ok(r.exitsT > 0 && r.exitsB > 0 && r.N < first.N && r.volume < first.volume)
  assert.ok(r.T_Bcl2 < first.T_Bcl2 && r.B_Bcl2 < first.B_Bcl2)
  assert.equal(r.divisionsT + r.divisionsB, 0)
  assert.throws(() => check({ ...r, totalB: r.totalB - 1 }, first))
  assert.throws(() => check({ ...r, T: r.T + 1 }, first))
  assert.throws(() => check({ ...r, arrestB: 1 }, first))
  const total = m.static.concat(m.occ.filter(Boolean)).reduce((sum, c) => sum + volumes[c.t], 0)
  assert.ok(Math.abs(total - m.packed) < 1e-5)
})
test('a cell can return with the same ID after a lymphatic delay, with no forced replacement', () => {
  const m = new Maintenance({ exit: 0 })
  const a = m.circuit.out[0][0]
  a.visits = 1
  a.ready = 1
  m.minute = 1
  m.circuit.deliver(m, 0)
  assert.equal(m.circuit.out[0].includes(a), false)
  assert.ok(m.circuit.blood[0].includes(a) || m.circuit.queue[0].some((q) => q.a === a))
  for (let j = 0; j < 5; j++) m.step()
  assert.equal(m.census().exitsT, 0)
})
test('a pulse changes the response only after input, while independent streams are reproducible', () => {
  const x = new Maintenance(),
    y = new Maintenance({ start: 1, dose: 1 })
  for (let j = 0; j < 60; j++) {
    x.step()
    y.step()
  }
  assert.deepEqual(x.census(), y.census())
  for (let j = 0; j < 30; j++) {
    x.step()
    y.step()
  }
  assert.equal(x.census().T_Cd69, 0)
  assert.ok(y.census().B_Cd69 > 0 && y.census().antigen > 0)
  assert.ok(genes(lymphocyte(1, 0, 'node', new Random(2))).every(Number.isFinite))
})
test('the 48-hour screen rejects transient lineage shifts and distinguishes a terminal pair', () => {
  const r = Array.from({ length: 289 }, (_, i) => ({
    minute: i * 10,
    N: 210,
    T: 100,
    B: 100,
    volume: 1,
    tissue70_minutes: i * 10,
  }))
  assert.equal(screen(r).joint, 1)
  r[1].T = 111
  r[1].B = 89
  assert.equal(screen(r).stable, 0)
  assert.equal(screen(r).persistent, 1)
  assert.equal(screen(r.slice(0, 144)), null)
  assert.throws(() => screen(r.slice(1)))
  assert.throws(() => config({ dose: -0.1 }))
  assert.throws(() => config({ hours: 1000 }))
})
