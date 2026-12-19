import { test } from 'node:test'
import assert from 'node:assert/strict'
import {
  arrest,
  capture,
  cellVolume,
  passageRate,
  recovery,
  Recirculation,
  volumeStep,
} from '../v11/traffic.js'
import { checkLedger, intervalBudget, screen } from '../v11/screen.js'
import { model } from '../v10/engine.js'
import { grid8 as g } from '../organ/anatomy.js'

test('packing pressure can take volume through the legacy floor and ceiling', () => {
  // Hold the applied packing pressure constant to probe both bounds.
  for (const fraction of [0.3, 0.62]) {
    let v = 1
    for (let j = 0; j < 1800; j++) v = volumeStep(v, fraction, 0.065, 2)
    assert.ok(fraction < 0.4 ? v < 0.99 ** 3 : v > 1.16 ** 3)
    assert.ok(v > 0 && Number.isFinite(v))
  }
  assert.equal(volumeStep(1, 0.4, 0.065, 1), 1)
  assert.ok(volumeStep(1, 0.4, 0.08, 1) < 1)
  assert.equal(volumeStep(1, 0.1, 0.9, 0), 1)
})
test('HEV arrest, S1P recovery, CCR7 retention and flow give different predictions', () => {
  assert.equal(arrest(0, 1, 1, { pnad: 0 }), 0)
  assert.equal(arrest(1, 0, 0, {}), 0)
  assert.ok(arrest(0, 1, 0, {}) > arrest(0, 0.1, 0, {}))
  assert.ok(arrest(1, 0, 1, {}) > 0)
  assert.equal(arrest(1, 1, 1, { sensitivity: { Ccr7: 0, Cxcr4: 0 } }), 0)
  for (const t of [0, 1]) {
    const rate = passageRate(t, 0.3, 0.2, 0, Infinity)
    assert.ok(rate > 0)
    assert.equal(passageRate(t, 0, 0.2, 0, Infinity), 0)
    assert.ok(passageRate(t, 0.3, 0.7, 0, Infinity) < rate)
    assert.ok(passageRate(t, 0.3, 0.2, 0.8, Infinity) < rate)
    assert.equal(passageRate(t, 0.3, 0.2, 0, 0), 0)
  }
  assert.ok(recovery(20) < recovery(3600))
  assert.equal(capture(0), 0)
  assert.ok(capture(1000) < capture(2000))
  assert.ok(capture(1e9) < 1)
})

const mock = () => ({
  cells: [],
  initial: { N: 0, volume: 2000000 },
  scale: 0.36,
  unit: 0.36,
  vol: 1,
  packet: 1,
  dt: 2,
  time: 0,
  nextID: 1,
  entry: 0,
  exit: 0,
  cfg: { seed: 301, entry: 1, exit: 1, traffic: 1 },
  fluid: {
    map: { get: () => ({ c: new Float32Array(g.mask.length).fill(0.8) }) },
    hyd: { outflux: 2000 },
  },
})
test('area-driven supply is independent of initial cell number and reproducible', () => {
  const run = (n, entry) => {
    const s = mock()
    s.cfg.entry = entry
    s.initial.N = n
    const traffic = new Recirculation(s)
    for (let j = 0; j < 300; j++) {
      s.time += 2
      traffic.recruit(s)
    }
    return traffic.metrics()
  }
  assert.deepEqual(run(1, 1), run(100000, 1))
  assert.ok(run(1, 1).offered > 0)
  assert.equal(run(300, 0).offered, 0)
  assert.ok(run(1, 1).overflow > 0)
})
test('waiting candidates stay outside tissue until passage, and rollback undoes admissions', () => {
  const s = mock(),
    boundary = new Recirculation(s)
  s.cfg.entry = 0
  const q = { gate: 0, t: 1, at: 0, next: 21 }
  boundary.queue.push(q)
  s.time = 20
  boundary.step(s)
  assert.equal(s.cells.length, 0)
  s.time = 480
  boundary.step(s)
  assert.equal(boundary.log.expired, 1)
  assert.equal(boundary.queue.length, 0)
  assert.equal(boundary.packed, 0)
  s.cfg.entry = 1
  for (let i = 0; i < 600 && !s.cells.length; i++) {
    s.time += 2
    boundary.step(s)
  }
  assert.ok(s.cells.length > 0)
  for (const a of s.cells) {
    assert.ok(!g.exit[a.i])
    assert.ok(a.birth > a.queuedAt)
    assert.ok(!g.insideVessel(a.x, a.y, a.z, a.i))
    boundary.rollback(a, s)
  }
  assert.ok(Math.abs(boundary.packed) < 1e-9)
  assert.equal(boundary.log.enteredT + boundary.log.enteredB, 0)
  assert.equal(boundary.log.waitSeconds, 0)
})
test('capture requires sinus contact and flow even at high exit exposure', () => {
  for (const mode of ['no flow', 'no sinus', 'pass']) {
    const sim = mock()
    if (mode === 'no flow') sim.fluid.hyd.outflux = 0
    sim.dt = 1e7
    const i = g.active.find((i) => Boolean(g.exit[i]) === (mode !== 'no sinus'))
    sim.cells = Array.from({ length: 30 }, (_, j) => ({
      uid: j + 1,
      i,
      t: j % 2,
      rad: 3,
      state: { activation: 0, Egress: 1 },
      r7: 0.1,
      birth: 0,
    }))
    const boundary = new Recirculation(sim)
    boundary.egress(sim)
    assert.equal(sim.exit > 0, mode === 'pass')
    assert.equal(sim.cells.length + sim.exit, 30)
    assert.ok(Math.abs(boundary.packed - sim.cells.reduce((v, a) => v + cellVolume(a), 0)) < 1e-9)
  }
})
test('full model keeps a lineage and queue ledger, legacy model remains selectable', () => {
  const s = model({ homeostasis: true })
  const first = s.metrics()
  for (let j = 0; j < 6; j++) s.step()
  const end = s.metrics()
  checkLedger(end, first)
  assert.throws(() => checkLedger({ ...end, waiting: end.waiting + 1 }, first))
  assert.throws(() => checkLedger({ ...end, enteredB: end.enteredB + 1 }, first))
  assert.ok(end.flowCapture > 0 && end.volume !== first.volume)
  assert.equal(model().coupling.home, undefined)
  assert.throws(() => new Recirculation({ ...mock(), cfg: { pnad: 1.2 } }))
})

test('intervals use incremental exposure and distinguish no contact from no exit', () => {
  const a = { time_s: 3600, B: 10, enteredB: 6, exitedB: 2, exposureB: 1000, personB: 35000 }
  const b = { ...a, time_s: 7200, B: 9, exitedB: 3, exposureB: 2800, personB: 71000 }
  const row = intervalBudget(a, b, 'B')
  assert.deepEqual([row.net, row.sinusFraction, row.exitsPerSinusHour], [-1, 0.05, 2])
  const c = { ...a, time_s: 7200, personB: 71000 }
  assert.equal(intervalBudget(a, c, 'B').exitsPerSinusHour, null)
  assert.equal(intervalBudget(a, { ...c, exposureB: 2000 }, 'B').exitsPerSinusHour, 0)
  assert.throws(() => intervalBudget(a, { ...b, exposureB: 1000 }, 'B'))
  assert.throws(() => intervalBudget(a, { ...b, B: 8 }, 'B'))
})

test('screen checks transient losses, drift and the ending pair separately', () => {
  const records = Array.from({ length: 37 }, (_, j) => ({
    time_s: j * 600,
    fluxError: 0,
    N: 100,
    T: 50,
    B: 50,
    DC: 0,
    Mac: 0,
    FRC: 0,
    volume: 1,
    entered: 0,
    exited: 0,
    tissue70_minutes: j * 10,
  }))
  assert.equal(screen(records).joint, 1)
  records[4].volume = 0.91
  assert.equal(screen(records).balance, 0)
  records[4].volume = 1
  records.at(-1).exited = 3
  records.at(-1).T = 47
  records.at(-1).N = 97
  assert.equal(screen(records).bounded, 1)
  assert.equal(screen(records).balance, 0)
  records.at(-1).tissue70_minutes = 110
  assert.equal(screen(records).pair, 0)
  assert.throws(() => screen(records.slice(1)))
})
