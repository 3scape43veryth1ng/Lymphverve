import { test } from 'node:test'
import assert from 'node:assert/strict'
import { Simulation, Tracers, grid, atlas, Random, predict, spawn, defaults } from '../src/simulation.js'
import { flow, transport, M, DT, H, radius2 } from '../src/flow.js'
import { Network, af } from '../src/protein.js'
import { asCSV, snapshot, readInput } from '../src/io.js'
import { paired, summary } from '../src/experiment.js'
const sum = (a) => a.reduce((s, b) => s + b, 0)

test('3991 spatial barcodes, normalized lineage weights and finite neural predictions', () => {
  assert.equal(new Set(atlas.spots.map((s) => s[0])).size, 3991)
  for (const s of atlas.spots) assert.ok(Math.abs(sum(s.slice(4)) - 10000) < 4)
  const { mean, sd } = predict(atlas.model.norm[0])
  assert.equal(mean.length, 26)
  assert.ok(mean.every(Number.isFinite) && sd.every(Number.isFinite))
  assert.ok(atlas.test.mae < atlas.test.meanBaseline)
})
test('Stokes–Brinkman continuity and linear pressure/viscosity scaling', () => {
  for (const k of [1, 8, 16]) {
    const f = flow(grid, k, 15, 1)
    assert.ok(f.err < 1e-7 && f.influx > 0 && Math.abs(1 - f.influx / f.outflux) < 1e-6)
    assert.ok(f.residual < 1e-5)
    const old = f.max
    f.scale(30, 1)
    assert.equal(f.max, 2 * old)
    f.scale(30, 2)
    assert.equal(f.max, old)
    f.scale(0, 1)
    assert.equal(f.max, 0)
  }
})
test('closed diffusion conserves mass and gives 6DΔt for one interior step', () => {
  const f = flow(grid, 8, 0),
    c = new Float64Array(M),
    work = c.slice(),
    D = 20
  const i = grid.at(0, 0, 0)
  c[i] = 1
  transport(grid, f, c, work, D, DT)
  assert.ok(Math.abs(sum(c) - 1) < 1e-12)
  const m2 = grid.active.reduce((s, j) => s + grid.pos[j].reduce((a, x) => a + x * x, 0) * c[j], 0)
  assert.ok(Math.abs(m2 - 6 * D * DT) < 1e-8)
  for (let n = 0; n < 100; n++) transport(grid, f, c, work, D, DT)
  assert.ok(Math.abs(sum(c) - 1) < 1e-10 && Math.min(...c) >= 0)
})
test('open transport loses exactly the mass leaving through the pressure ports', () => {
  const f = flow(grid),
    c = new Float64Array(M)
  for (const i of grid.active) c[i] = 1
  const removed =
    (grid.active.reduce((x, i) => x + (grid.port[i] ? Math.max(0, -f.net[i]) : 0), 0) * DT) / H
  transport(grid, f, c, c.slice(), 14, DT)
  assert.ok(Math.abs(sum(c) + removed - grid.active.length) < 1e-8)
})
test('same seed reproduces cell states even if passive tracers are rendered', () => {
  const a = new Simulation({ n: 260 }),
    b = new Simulation({ n: 260 }),
    t = new Tracers(a)
  for (let i = 0; i < 12; i++) {
    a.step()
    t.step(a)
    b.step()
  }
  assert.deepEqual(a.cells, b.cells)
  assert.ok(t.points.every((p) => radius2(...p.p) <= 1))
  assert.notDeepEqual(a.cells[4], spawn({ ...defaults, seed: 12, n: 260 })[4])
  assert.equal(readInput(snapshot(a)).custom.length, a.cells.length)
})
test('valid parameter extremes remain finite and in-domain', () => {
  for (const config of [
    { dp: 35, mu: 0.6, diff: 2, k: 16, noise: 2, taxis: 2, source: 2 },
    { dp: 0, diff: 0, k: 1, source: 0, noise: 0 },
  ]) {
    const s = new Simulation({ ...config, n: 600 })
    for (let i = 0; i < 65; i++) s.step()
    for (const f of [...s.c, s.bound]) assert.ok(Math.min(...f) >= 0 && Math.max(...f) < 200)
    for (const c of s.cells) {
      assert.ok(radius2(c.x, c.y, c.z) <= 0.966)
      assert.ok([...c.rna, ...c.signal].every((v) => v >= 0 && v <= 1))
      if (c.t === 5) assert.equal(c.path, 0)
    }
    if (config.source === 0) assert.ok(s.c.every((f) => sum(f) === 0))
  }
})
test('contact force is symmetric for an isolated pair', () => {
  const s = new Simulation({}, [
    { x: 0, y: 0, z: 0, t: 0 },
    { x: 5, y: 0, z: 0, t: 1 },
  ])
  assert.ok(s.cells[0].fx < 0)
  assert.equal(s.cells[0].fx, -s.cells[1].fx)
})
test('Gaussian moments, Brownian law and independent passive particles', () => {
  const r = new Random(91),
    n = 60000,
    D = 14
  let s = 0,
    q = 0
  for (let i = 0; i < n; i++) {
    const x = r.norm() * Math.sqrt(2 * D * DT)
    s += x
    q += x * x
  }
  assert.ok(Math.abs(s / n) < 0.1)
  assert.ok(Math.abs(q / n / (2 * D * DT) - 1) < 0.02)
})
test('all three AlphaFold chains remain stationary at zero noise and stable when heated', () => {
  for (const p of af) {
    const n = new Network(p)
    assert.ok(n.step(0) < 1e-10)
    let d
    for (let i = 0; i < 100; i++) d = n.step(2)
    assert.ok(d > 0 && d < 2)
  }
})
test('paired runs with unchanged condition have zero difference', () => {
  let rows
  for (const a of paired({ ...defaults, n: 300 }, null, 'dp', 15, 20, 1)) rows = a.rows
  for (const key of ['msd', 'erk', 'pairs', 'b', 't']) assert.equal(summary(rows, key).diff, 0)
})
test('CSV and JSON validation reject unsupported labels, off-grid coordinates and invalid physics', () => {
  const h = 'type,x_um,y_um,z_um\n'
  for (const r of ['bad,0,0,0', 'B,0,,0', 'T,2000,0,0', 'DC,NaN,2,3'])
    assert.throws(() => readInput(h + r))
  assert.throws(() => readInput('{"version":1,"config":{"mu":0}}'))
  assert.equal(readInput(h + 'T,-20,10,23').custom[0].t, 0)
})
