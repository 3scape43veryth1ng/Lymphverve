import { withArchive } from './fixture.js'
import { test } from 'node:test'
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'
import { Simulation, defaults, Random, spawn, grid, Tracers } from '../mouse/simulation.js'
import { DT, H, M, flow, transport, radius2, zones } from '../mouse/flow.js'
import { readInput, snapshot, validate } from '../mouse/io.js'
import { measure } from '../mouse/stats.js'
import { stratified, lineage } from '../mouse/checks.js'
import { paired, summary } from '../mouse/experiment.js'
const sum = (a) => a.reduce((s, x) => s + x, 0)
function near(a, b, tol = 1e-8) {
  assert.ok(Math.abs(a - b) < tol, a + ' != ' + b)
}
const pts = (cs) => cs.map((c) => [c.x, c.y, c.z, c.t])
test('mouse type sampler is an independent random stream; no lineage compartments', () => {
  const cells = spawn(defaults),
    rng = new Random(defaults.seed ^ 54203)
  assert.deepEqual(zones, ['Parenchyma', 'Subcapsular sinus', 'Lymphatic sinus', 'Near HEV'])
  assert.ok(grid.hev.length > 0 && grid.exit.some((v) => v))
  for (const c of cells) {
    const u = rng.next()
    assert.equal(
      c.t,
      [0.43, 0.76, 0.808, 0.851, 0.872, 0.972, 1].findIndex((v) => v > u),
    )
    assert.ok(radius2(c.x, c.y, c.z) <= 0.945)
  }
  assert.deepEqual(pts(cells), pts(spawn({ ...defaults, entry: 0, locality: 0, feedback: 0 })))
})
test('FRCs start identically. Permuting feedback preserves marginal sources on the same snapshot', () => {
  const a = new Simulation({ n: 1000 })
  assert.equal(new Set(a.nodes.map((c) => c.rna.slice(4).join())).size, 1)
  for (let i = 0; i < 10; i++) a.step()
  const v = a.src.map(sum),
    before = a.nodes.map((c) => c.rna[4])
  a.set('locality', 0)
  a.sources()
  const after = a.nodes.map((c) => c.rna[4])
  assert.notDeepEqual(before, after)
  assert.deepEqual(before.sort(), after.sort())
  for (const i of [0, 1, 3]) near(v[i], sum(a.src[i]))
})
test('hydraulic conservation including the blood sink, zero driving pressure and linear scaling', () => {
  for (const k of [1, 8, 16]) {
    const f = flow(grid, k, 15, 1)
    assert.ok(f.absorbed > 0 && f.outflux > 0 && f.err < 1e-7)
    near(f.influx, f.outflux + f.absorbed, 0.01)
    const max = f.max
    f.scale(30, 2)
    near(f.max, max)
    f.scale(0, 1)
    assert.equal(f.influx + f.absorbed + f.max, 0)
  }
})
test('diffusion conserves solute in the closed limit with moment 6Dt, advection loses only sink masses', () => {
  const f = flow(grid, 8, 0),
    a = new Float64Array(M),
    w = a.slice()
  a[grid.at(0, 0, 0)] = 1
  transport(grid, f, a, w, 20, DT)
  near(sum(a), 1)
  near(sum(grid.active.map((i) => a[i] * sum(grid.pos[i].map((x) => x * x)))), 6 * 20 * DT)
  f.scale(15, 1)
  a.fill(1)
  transport(grid, f, a, w, 10, DT)
  near(M - sum(a), (DT * (f.absorbed + f.outflux)) / H ** 3, 1e-6)
})
test('conditional null preserves composition within anatomy even with pure compartments', () => {
  const c = [0, 5, 100, 105].map((x, i) => ({ x, y: 0, z: 0, t: i >> 1, reg: i >> 1 }))
  const m = measure(c, 1, 45, 199),
    s = stratified(c)
  assert.equal(m.bb, 1)
  assert.equal(m.tt, 1)
  assert.equal(m.bt, 0)
  near(m.sep, 200 / 3)
  near(m.sep, s.local.sep)
  assert.equal(s.local.sep_cond, 0)
  assert.equal(s.local.p, 1)
  near(lineage(s.local).t_neighbor_pp, 200 / 3)
  near(lineage(s.local).b_neighbor_pp, 200 / 3)
  assert.equal(lineage({ nB: 2, nT: 2, bb: 0, tt: 1, bt: 0 }).b_neighbor_pp, null)
  assert.equal(measure(c.slice(0, 2)).sep, null)
  assert.equal(measure(c, 10).sep, null)
})
test('fast radius search equals exact pair enumeration on the expanded domain', () => {
  const c = spawn({ ...defaults, n: 1800 })
  for (const q of c) q.reg = grid.region[q.idx]
  const audit = stratified(c, 1.27)
  for (const [k, r] of [30, 45, 75].entries()) {
    const m = measure(c, 1.27, r)
    for (const key of ['bb', 'bt', 'tt'])
      assert.equal(m[key], sum(audit.intervals.slice(0, k + 1).map((x) => x[key])))
  }
})
test('fixed matrix stops expansion, closed gates conserve cells, tracers are passive', () => {
  const cfg = { n: 420, entry: 0, egress: 0, elastic: 0, feedback: 0 },
    a = new Simulation(cfg),
    b = new Simulation(cfg),
    tr = new Tracers(a),
    base = pts(a.nodes)
  for (let i = 0; i < 30; i++) {
    a.step()
    tr.step(a)
    b.step()
  }
  assert.equal(a.cells.length, 420)
  assert.equal(a.scale, 1)
  assert.deepEqual(pts(a.nodes), base)
  assert.equal(a.metrics().focus, 0)
  assert.deepEqual(snapshot(a), snapshot(b))
  assert.ok(Math.max(...a.bound) > 0)
})
test('maximum transport settings keep all fields finite and nonnegative', () => {
  const a = new Simulation({ n: 1600, dp: 35, mu: 0.6, k: 16, diff: 2, source: 2, egress: 3, entry: 3 })
  for (let i = 0; i < 30; i++) a.step()
  for (const f of [...a.c, a.bound]) assert.ok(f.every((x) => x >= 0 && Number.isFinite(x)))
  assert.equal(a.cells.length, a.initial + a.arrivals - a.departures)
  assert.equal(new Set(a.cells.map((x) => x.uid)).size, a.cells.length)
  assert.ok(a.cells.every((c) => c.signal.concat(c.rna).every((x) => x >= 0 && x <= 1)))
})
test('input/exports round trip, bad coordinates, old JSON and invalid integer knobs rejected', () => {
  const s = new Simulation({ n: 400 }),
    csv = snapshot(s)
  assert.equal(new Set(csv.split('\n').map((l) => l.split(',').length)).size, 1)
  assert.equal(readInput(csv).custom.length, 400)
  assert.throws(() => readInput('type,x_um,y_um,z_um\nB,800,0,1'))
  assert.throws(() => readInput('{"version":1,"config":{}}'))
  assert.throws(() => validate({ locality: 0.4 }))
  const tiny = new Simulation({ entry: 0, egress: 0 }, readInput('type,x_um,y_um,z_um\nT,0,0,0').custom)
  tiny.step()
  assert.equal(tiny.scale, 1)
  assert.equal(tiny.metrics().sep, null)
})
test('paired setting at identical values yields identical trajectories', () => {
  let rows
  for (const g of paired({ ...defaults, n: 400 }, null, 'clec', 1, 20, 2)) rows = g.rows
  const r = summary(rows, 'sep')
  assert.deepEqual(r.A, r.B)
  assert.equal(r.diff, 0)
  assert.equal(r.sd, 0)
})
withArchive('mouse/examples/locality.csv')('default 10-minute run reproduces the distributed 61-point baseline', () => {
  const [header, ...data] = readFileSync(
    new URL('../mouse/examples/locality.csv', import.meta.url),
    'utf8',
  )
    .trim()
    .split('\n')
  const a = new Simulation()
  for (let k = 0; k < 300; k++) a.step()
  assert.equal(a.history.length, 61)
  for (const [j, h] of a.history.entries()) {
    const line = data[j].split(',')
    for (const [key, v] of Object.entries(h)) near(v, +line[header.split(',').indexOf(key)], 1e-6)
    assert.equal(h.count, 4000 + h.entry - h.exit)
  }
})
import { readCloud, profile } from '../mouse/reference.js'
test('independent 3D comparison uses world coordinates and matches internal pair counts', () => {
  const s = new Simulation({ n: 1200 })
  s.scale = 1.16
  const ext = readCloud(snapshot(s))
  const a = profile(ext),
    b = stratified(s.cells, s.scale).intervals
  for (const [i, x] of a.entries()) for (const key of ['bb', 'tt', 'bt', 'sep']) near(x[key], b[i][key])
  assert.throws(() => readCloud('type,x_um,y_um,z_um\nT,0,0,0\nB,32,56,0'))
})
