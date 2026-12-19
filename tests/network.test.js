import test from 'node:test'
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'
import { model, settings } from '../v10/engine.js'
import { CoupledFluid, exchange } from '../v10/transport.js'
import { makeState, sense } from '../v10/program.js'
import { SignalRegistry } from '../v10/registry.js'
import { population, condition } from '../v10/spatial.js'
import { predict } from '../v10/predict.js'
import { grid8 as g } from '../organ/anatomy.js'
import { parameters } from '../organ/engine.js'
import { sample } from '../organ/observer.js'
import example from '../v10/examples/extension.json' with { type: 'json' }
const pbs = () => population(readFileSync('atlas/examples/visium_pbs.csv', 'utf8'))
const approx = (a, b, eps = 1e-8) => assert.ok(Math.abs(a - b) < eps, a + ' ≠ ' + b)
test('only eligible rules contribute and user additions are explicitly exploratory', () => {
  const base = new SignalRegistry(example)
  const expanded = new SignalRegistry(example, { evidence: 'explore', antigen: 1 })
  assert.equal(base.fields.length, 12)
  assert.equal(base.rules.length, 17)
  assert(!base.fields.some((m) => m.id === 'TestCue' || m.id === 'IL4'))
  assert(expanded.fields.some((m) => m.id === 'TestCue'))
  assert(expanded.audit.some((a) => a.status === 'outside-tissue'))
  assert(expanded.byType.LEC.some((c) => c.ligand === 'IL17A'))
  assert.equal(expanded.byType.FRC.filter((r) => r.ligand === 'LT').length, 1)
  assert.throws(
    () => new SignalRegistry({ ...example, signals: [...example.signals, ...example.signals] }),
  )
  assert.throws(() => new SignalRegistry({ ...example, rules: [{ ...example.rules[0], kd: 0 }] }))
  assert.throws(
    () =>
      new SignalRegistry({ ...example, rules: [{ ...example.rules[0], effects: { protein: 1 } }] }),
  )
  assert.throws(() => settings({ antigen: 1 }))
})
test('combined competitive occupancy stays bounded and membrane availability recovers', () => {
  const r = new SignalRegistry(),
    f = new CoupledFluid(parameters, r)
  const a = { t: 0, i: g.active[15], fx: 0, fy: 0, fz: 0 }
  const s = makeState(a, r, {}, {}),
    j = s.rules.findIndex((x) => x.ligand === 'CCL19')
  const k = s.rules.findIndex((x) => x.ligand === 'CCL21'),
    q = s.rules[j].group
  assert.equal(q, s.rules[k].group)
  f.c[1][a.i] = f.c[2][a.i] = 11
  for (let n = 0; n < 50; n++) sense(a, 10, {})
  approx(s.occ[j] + s.occ[k], 20 / 21)
  assert(s.surface[q] < 0.8)
  f.c[1][a.i] = f.c[2][a.i] = 0
  for (let n = 0; n < 100; n++) sense(a, 10, {})
  assert(s.surface[q] > 0.99999 && s.occ[j] < 1e-7)
})
test('a new matrix-binding species is conservative under transport in a closed organ', () => {
  const add = structuredClone(example)
  add.signals[0].decay = 0
  const cfg = { ...parameters, dp: 0, evidence: 'explore' }
  const r = new SignalRegistry(add, cfg),
    f = new CoupledFluid(cfg, r)
  f.solve(0.36, 1)
  const m = f.map.get('TestCue')
  m.c[g.active[12]] = 4
  m.active = true
  for (let j = 0; j < 50; j++) f.evolve(2, 0.36)
  const sum = (b) => b.reduce((a, v) => a + v, 0)
  approx(sum(m.c) + sum(m.bound), 4)
  assert(sum(m.bound) > 0 && Math.min(...m.c) >= 0)
  approx(exchange(0.1, 0, [1, 0, 10], 100), 0.1)
  approx(exchange(0, 0.2, [0, 1, 10], 100), -0.2)
})
test('new contacts, ligand maps and receptor effects reach the moving cells, not the legacy engine', () => {
  const m = model({ evidence: 'explore', period: 2 }, undefined, undefined, example)
  const t = m.cells.find((c) => c.t === 0 && c.st > 0)
  m.step()
  const k = t.state.rules.findIndex((r) => r.ligand === 'TestCue')
  assert(k >= 0 && t.state.local.some((v) => v > 0))
  assert(m.cells.some((c) => c.state.Reporter > 0))
  assert(m.fluid.map.get('TestCue').c.some((v) => v > 0))
  assert(m.coupling.lec.some((a) => a.state.diameter !== 1))
  assert(m.fluid.lymph.some((x) => x !== 1))
  assert(m.fluid.balance < 1e-6)
  assert(m.cells.every((c) => Number.isFinite(c.speed) && c.state.activation === 0))
  assert.equal(sample(m).measures[1].minutes, 0)
})
test('matched spatial initialization never uses B/T labels, and can only enter twin mode', () => {
  const data = pbs()
  assert.equal(data.spots.length, 369)
  assert.throws(() => model({ mode: 'twin' }))
  assert.throws(() => model({}, undefined, undefined, undefined, condition(data)))
  assert.throws(() => condition({ ...data, kind: 'individual' }))
  const a = model({ bankF: 301, bankP: 302 })
  const b = model(
    { bankF: 301, bankP: 302, mode: 'twin' },
    undefined,
    undefined,
    undefined,
    condition(data),
  )
  const start = (s) => s.cells.map((a) => [a.t, a.x, a.y, a.z, a.fdc])
  assert.deepEqual(start(a), start(b))
  assert.notDeepEqual(a.fluid.c[0], b.fluid.c[0])
  assert(a.nodes.every((c) => !c.fdc))
})
test('permeability feeds back into the hydraulic solution, conserving volume', () => {
  const m = model({})
  const old = m.metrics()
  const k = m.fluid
  for (const i of g.med) k.lymph[i] *= 1.4
  k.solve(m.scale, m.mass)
  assert.notEqual(old.outflow, m.metrics().outflow)
  assert(k.balance < 1e-6)
})
test('conditional expression inference fails closed for missing features and cell types', () => {
  const net = {
    types: ['B'],
    features: ['type.B', 'ERK'],
    center: [0, 0.1],
    rows: [['Test', 0.5, 0.03, 0.1, 0.2]],
  }
  const t = { type: 'B', features: { ERK: 0.6 } }
  approx(predict(net, t)[0].estimate, 0.7)
  assert.deepEqual(predict(net, { type: 'LEC' }), [])
  assert.throws(() => predict(net, { type: 'B', features: {} }))
})
test('organizer memory can modulate LT response without pre-assigning mature sites', () => {
  const o = model({ historyLT: true, evidence: 'explore', mobility: { Mapk1: 30 } })
  assert(o.initial.organizer.min < o.initial.organizer.max)
  assert(o.nodes.every((a) => !a.fdc && !a.mrc))
  assert(o.cells.every((c) => c.lag.erk > 0))
  assert.throws(() => settings({ historyLT: true }))
})
test('paired expression affects future sensitivity only after its horizon', async () => {
  const { scheduled } = await import('../v10/predict.js')
  const r = new SignalRegistry(),
    f = new CoupledFluid(parameters, r)
  f.solve(0.36, 1)
  const a = { t: 1, i: g.active[35], fx: 0, fy: 0, fz: 0, speed: 0, erk: 0 }
  const s = makeState(a, r, {}, {}),
    k = s.rules.findIndex((q) => q.complex === 'Cxcr5')
  const learned = scheduled(
    {
      types: ['B'],
      center: [0],
      mode: 'paired',
      seconds: 20,
      rows: [['Cxcr5', 1, 0.1, 1]],
      features: ['ERK'],
    },
    r,
    20,
  )
  learned(a, f, 20)
  a.erk = 1
  learned(a, f, 40)
  approx(s.expression[k], 1)
  learned(a, f, 60)
  assert(s.expression[k] > 1 && s.expression[k] < 1.42)
})
test('antigen pulses start at time zero, after the equilibration of endogenous solutes', () => {
  const sim = model({ evidence: 'explore', antigen: 1, pulseSeconds: 2 })
  const antigen = sim.fluid.map.get('Antigen').c
  assert(antigen.every((v) => v === 0))
  sim.step()
  assert(antigen.some((v) => v > 0))
  antigen.fill(0)
  sim.step()
  assert(antigen.every((v) => v === 0))
  assert.throws(() => model({ antigen: 1 }))
})
test('the external bridge audit is read-only and distinguishes tissue from the full support', async () => {
  const { topology } = await import('../v10/diagnose.js')
  const sim = model({ bankF: 301, bankP: 301 })
  const lymph = sim.cells.filter((c) => c.t < 2)
  const d = {
    sites: lymph.map((a, id) => ({ id, x: a.x * sim.unit, y: a.y * sim.unit, z: a.z * sim.unit })),
    labels: lymph.map((a) => a.t),
    frc: [],
    s: sim.unit,
  }
  const original = structuredClone(d)
  const result = topology(d)
  assert(result.whole_probes > result.tissue_probes)
  assert.equal(result.external_bridge, null)
  assert.equal(result.all_count, sample(sim, null).measures[1].count)
  assert.equal(result.tissue_count, sample(sim, null, true).measures[1].count)
  assert.deepEqual(d, original)
})
test('the composition check holds local-to-global B/T odds fixed', async () => {
  const { adjustedThreshold } = await import('../v10/diagnose.js')
  const initial = { B: 2, T: 3 }
  approx(adjustedThreshold(initial, { B: 6, T: 9 }), 0.7)
  const p = adjustedThreshold(initial, { B: 4, T: 3 })
  assert(p > 0.7)
  approx(p / (1 - p), (2 * 7) / 3)
  assert.throws(() => adjustedThreshold(initial, { B: 2, T: 0 }))
})
