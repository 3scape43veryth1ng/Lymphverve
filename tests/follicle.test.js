import { withArchive } from './fixture.js'
import { test } from 'node:test'
import assert from 'node:assert/strict'
import { Simulation as Legacy } from '../mouse/simulation.js'
import { Simulation, defaults, grid } from '../follicle/live.js'
import { phenotypes, atlas, develop, initStroma, emit } from '../follicle/stroma.js'
import { detect, graph, assess, connect, alternate, summaries, section } from '../follicle/detector.js'
import { validate, readInput, snapshot } from '../follicle/io.js'
import { readFileSync } from 'node:fs'
const sum = (a) => a.reduce((x, y) => x + y, 0)
const close = (x, y) => assert.ok(Math.abs(x - y) < 1e-8, x + ' != ' + y)
test('no B-specific coordinates, MRC scaffold, FDC seeds or hidden initial sources', () => {
  const a = new Simulation({ n: 1300 }),
    b = new Legacy({ n: 1300 })
  const xyz = (o) => o.cells.map((c) => [c.t, c.x, c.y, c.z])
  assert.deepEqual(xyz(a), xyz(b))
  assert.ok(a.nodes.every((c) => c.w[1] === 1 && c.w[3] === 0 && c.w[2] === 0))
  assert.equal(new Set(a.nodes.map((c) => c.rna.slice(4).join())).size, 1)
  assert.equal(a.history[0].persistent, 0)
})
test('legacy counterfactual uses exact v2 trajectories', () => {
  const a = new Simulation({ n: 1100, mechanism: 0 }),
    b = new Legacy({ n: 1100 })
  for (let i = 0; i < 64; i++) {
    a.step()
    b.step()
  }
  for (const [k, v] of Object.entries(b.metrics())) close(a.metrics()[k], v)
  assert.deepEqual(
    a.cells.map((c) => c.x),
    b.cells.map((c) => c.x),
  )
})
test('no coordinate is read by the phenotype update; MRC-like state precedes maturation and gates decay', () => {
  const a = { rna: [] },
    b = { rna: [] }
  initStroma(a)
  initStroma(b)
  develop(a, 12, 1, 16, defaults, 2)
  assert.equal(a.w[3], 0)
  assert.ok(a.w[2] > 0)
  for (let i = 0; i < 400; i++) {
    develop(a, 12, 1, 16, defaults, 2)
    develop(b, 12, 1, 16, { ...defaults, tnf: 0 }, 2)
    assert.ok(a.w.every((v) => v >= -1e-12 && v <= 1))
    close(sum(a.w), 1)
  }
  assert.equal(b.w[3], 0)
  assert.ok(a.w[3] > 0.5)
  const v = a.w[3]
  for (let i = 0; i < 500; i++) develop(a, 0, 6, 0, defaults, 2)
  assert.ok(a.w[3] < v * 0.2)
})
test('four subtypes and spatial gains correspond to the actual tables', () => {
  assert.equal(Object.keys(atlas.atlas).length, 9)
  assert.deepEqual(atlas.counts, [90, 15, 23, 23])
  assert.equal(phenotypes.length, 4)
  const a = { rna: [], w: [0, 0, 0, 1] },
    b = { rna: [], w: [1, 0, 0, 0] }
  emit(a, a, defaults)
  emit(b, b, defaults)
  for (const [k, key] of ['Cxcl13', 'Ccl21a', 'Ccl19'].entries()) {
    close(
      a.rna[4 + k] / b.rna[4 + k] / (atlas.atlas.FDC[key] / atlas.atlas['Ccl19hi TRC'][key]),
      atlas.spatial[key].ratio,
    )
  }
})
test('permutation and averaging preserve total stromal flux for a fixed state', () => {
  const s = new Simulation({ n: 1000, gain: 4 })
  for (let i = 0; i < 22; i++) s.step()
  const v = s.src.map(sum)
  for (const [k, w] of [
    ['locality', 0],
    ['hetero', 0],
  ]) {
    s.set(k, w)
    s.sources()
    for (const i of [0, 1, 3]) close(sum(s.src[i]), v[i])
  }
})
test('3D candidates require a persistent B-rich core and a less enriched shell, independent of FDC', () => {
  const cells = []
  for (let i = -2; i <= 2; i++)
    for (let j = -2; j <= 2; j++)
      for (let k = -2; k <= 2; k++)
        cells.push({ uid: cells.length, t: 1, x: i * 11, y: j * 11, z: k * 11, reg: 0 })
  for (let i = 0; i < 30; i++)
    cells.push({ uid: cells.length, t: 0, x: 80 * Math.cos(i), y: 80 * Math.sin(i), z: 0, reg: 1 })
  let a = assess(cells, 1)
  assert.equal(a.length, 1)
  assert.equal(a[0].fdc, 0)
  a = assess(cells, 1, a)
  assert.equal(summaries(a).persistent, 0)
  a = assess(cells, 1, a)
  assert.equal(summaries(a).persistent, 1)
  assert.equal(
    assess(
      cells.map((c) => ({ ...c, t: 1 })),
      1,
    ).length,
    0,
  )
  assert.equal(
    assess(
      cells.map((c) => ({ ...c, z: 0 })),
      1,
    ).length,
    0,
  )
  assert.equal(connect(a, [{ x: 70, y: 0, z: 0, streak: 1 }])[0].streak, 1)
})
test('conditional null preserves counts in each structure and does not affect dynamics', () => {
  const s = new Simulation({ n: 1700 }),
    g = graph(s.cells, s.scale),
    l = alternate(g, 12345)
  for (const stratum of g.strata)
    assert.equal(sum(stratum.map((i) => g.labels[i])), sum(stratum.map((i) => l[i])))
  assert.notDeepEqual(l, g.labels)
  assert.deepEqual(l, alternate(g, 12345))
})
test('versioned input and stable export schema', () => {
  const s = new Simulation({ n: 900 })
  const csv = snapshot(s)
  assert.equal(new Set(csv.split('\n').map((s) => s.split(',').length)).size, 1)
  assert.equal(readInput(csv).custom.length, 900)
  assert.throws(() => validate({ gain: 9 }))
  assert.throws(() => validate({ mechanism: 0.5 }))
  assert.throws(() => readInput('{"version":2,"config":{}}'))
})
withArchive('follicle/examples/end.csv')('seed 42, fourfold hypothesis: live observer reproduces the batch endpoint', () => {
  const [head, ...rows] = readFileSync(new URL('../follicle/examples/end.csv', import.meta.url), 'utf8')
    .trim()
    .split('\n')
  const line = rows.find((l) => l.startsWith('gain4,42,')).split(',')
  const s = new Simulation({ gain: 4 })
  while (s.time < 1200) s.step()
  const metrics = s.history.at(-1)
  for (const key of [
    'b_pp',
    't_pp',
    'candidate',
    'persistent',
    'fdcNear',
    'fdc',
    'sep',
    'maxCore',
    'vol',
  ])
    close(metrics[key], +line[head.split(',').indexOf(key)])
})
test('sharing the CXCL13 increment keeps baseline heterogeneity and preserves instantaneous flux', () => {
  const s = new Simulation({ n: 1200, gain: 4 })
  for (let i = 0; i < 40; i++) s.step()
  const prior = s.nodes.map((c) => c.rna[4]),
    total = sum(s.src[1])
  s.set('localExtra', 0)
  s.sources()
  close(sum(s.src[1]), total)
  const extra = s.nodes.map((c) => c.rna[4] * (c.multiplier - 1))
  assert.ok(extra[0] > 0)
  extra.forEach((v) => close(v, extra[0]))
  assert.deepEqual(
    prior,
    s.nodes.map((c) => c.rna[4]),
  )
  s.set('mechanism', 0)
  for (const c of s.nodes) {
    assert.deepEqual(c.w, [0, 1, 0, 0])
    close(c.multiplier, 1)
    close(sum(c.rna.slice(7)), 0)
  }
})
withArchive('follicle/examples/end.csv')('all 110 runs have a consistent endpoint, controls and geometry', () => {
  const read = (name) => {
    const [header, ...data] = readFileSync(
      new URL('../follicle/examples/' + name + '.csv', import.meta.url),
      'utf8',
    )
      .trim()
      .split(/\r?\n/)
    return data.map((line) => {
      const a = line.split(',')
      assert.equal(a.length, header.split(',').length)
      return Object.fromEntries(header.split(',').map((k, i) => [k, i ? +a[i] : a[i]]))
    })
  }
  const end = ['end', 'check', 'followup', 'boundary'].flatMap(read).filter((x) => x.time === 1200)
  assert.equal(end.length, 110)
  assert.equal(new Set(end.map((o) => o.arm + '-' + o.seed)).size, 110)
  const sites = ['centers', 'boundary_centers'].flatMap(read)
  for (const e of end) {
    assert.ok(e.persistent <= e.candidate)
    if (e.seed < 100 && !['weakTNF', 'gain4Weak', 'spreadExtra'].includes(e.arm))
      assert.equal(e.persistent, sites.filter((o) => o.arm === e.arm && o.seed === e.seed).length)
  }
  const gain = end.filter((o) => o.arm === 'gain4')
  assert.equal(gain.length, 10)
  assert.ok(gain.every((o) => o.persistent > o.nullMax))
  const c = read('series')
  assert.equal(c.length, 660)
  assert.ok(c.filter((o) => o.time === 0).every((o) => o.fdc === 0 && o.persistent === 0))
  assert.ok(c.filter((o) => o.time === 600).every((o) => o.persistent === 0))
})
