import { withArchive } from './fixture.js'
import test from 'node:test'
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { Organ, config } from '../organ/engine.js'
import { grid8, radius2, inner } from '../organ/anatomy.js'
import { matched } from '../study/matched.js'
import { reader } from '../study/probes.js'
import { maskPoints, accessible } from '../study/mask.js'
import { saddle } from '../study/scan.js'
import { Assay } from '../boundary/assay.js'
import { sample } from '../organ/observer.js'
import { nearFrc } from '../study/volume.js'
const states = (sim) => sim.cells.map((a) => [a.uid, a.t, a.x, a.y, a.z, a.rad])
const motion = (sim) => sim.cells.map((a) => [a.u, a.v, a.w, a.rand.seed, a.rand.spare])
const build = (F, P, M = 301) => new Organ({ motionSeed: M }, {}, {}, matched(F, P))
test('F, P and M are independent at initialization, including UIDs and radii', () => {
  const base = build(301, 301)
  const data = [build(302, 301), build(301, 302), build(301, 301, 302)]
  const [F, P, M] = data
  for (const s of [base, ...data]) {
    assert.equal(s.edges.length, 492)
    assert.equal(s.nodes.length, 123)
    assert.deepEqual(
      s.cells.map((c) => [c.t, c.uid, c.rad]),
      base.cells.map((c) => [c.t, c.uid, c.rad]),
    )
    assert.equal(s.cells.length, 4653)
    assert(
      s.cells.every(
        (c) => radius2(c.x, c.y, c.z) < inner ** 2 && !grid8.insideVessel(c.x, c.y, c.z, c.i, 0),
      ),
    )
    assert.equal(sample(s).measures[1].count, 0)
    assert.equal(sample(s, null, true).measures[1].count, 0)
    assert(s.nodes.every((a) => !a.fdc))
  }
  assert.deepEqual(states(F).slice(123), states(base).slice(123))
  assert.notDeepEqual(states(F).slice(0, 123), states(base).slice(0, 123))
  assert.notDeepEqual(F.edges, base.edges)
  assert.deepEqual(states(P).slice(0, 123), states(base).slice(0, 123))
  assert.deepEqual(P.edges, base.edges)
  assert.notDeepEqual(states(P).slice(123), states(base).slice(123))
  assert.deepEqual(states(M), states(base))
  assert.deepEqual(motion(F), motion(base))
  assert.deepEqual(motion(P), motion(base))
  assert.notDeepEqual(motion(M), motion(base))
  assert.throws(() => matched(303, 302))
  assert.throws(() => config({ motionSeed: -1 }))
})
test('fast correction searches agree with original force and pair order', () => {
  const x = build(302, 301, 302),
    y = build(302, 301, 302)
  y.cfg.quickContact = true
  for (let i = 0; i < 50; i++) {
    x.step()
    y.step()
    assert.deepEqual(states(x), states(y))
    assert.equal(x.maxOver, y.maxOver)
    assert.equal(x.contacts, y.contacts)
    const original = y.penetrations.map((a) => a.uid)
    y.compressed()
    assert.deepEqual(
      y.penetrations.map((a) => a.uid),
      original,
    )
  }
  assert.deepEqual(x.metrics(), y.metrics())
})
test('spatially indexed observer has the same support and counts as v8', () => {
  const a = build(301, 302)
  const sites = a.cells
    .filter((c) => c.t < 2)
    .map((q, id) => ({ x: 0.36 * q.x, y: 0.36 * q.y, z: 0.36 * q.z, id }))
  const model = { s: 0.36, sites, frc: [] }
  const x = new Assay(model),
    y = reader(model)
  assert.equal(y.points.length, 1795)
  for (const p of y.points) {
    assert.deepEqual([...p.group], [...x.points[p.id].group])
    assert.deepEqual(p.links, x.points[p.id].links)
  }
  y.last = [{ stale: true }]
  y.tracks = 55
  y.steps = 9
  const t = maskPoints(y)
  assert.deepEqual([t.last, t.tracks, t.steps], [[], 0, 0])
  assert.equal(y.tracks, 55)
  assert.equal(t.points.length, 1269)
  assert.equal(maskPoints(y, false).points.length, 1280)
  assert.equal(y.points.length, 1795)
  assert(t.points.every((p) => p.links.every((k) => t.points[k].links.includes(p.id))))
  assert(!accessible(48, 0, 36))
  assert(accessible(36, 0, 36))
})
test('saddle is strongest of minimum-support paths, no implied bridge with one core', () => {
  const pts = [
    { id: 0, links: [1, 2], fraction: 0.9 },
    { id: 1, links: [0, 3], fraction: 0.35 },
    { id: 2, links: [0, 3], fraction: 0.61 },
    { id: 3, links: [1, 2], fraction: 0.8 },
  ]
  const groups = [{ ids: [0] }, { ids: [3] }]
  assert.equal(saddle(pts, groups).id, 2)
  assert.equal(saddle(pts, groups.slice(1)), null)
})
withArchive('study/assets/study.json.gz')('bundled 340 min probe, graph and threshold identity', () => {
  const bundle = JSON.parse(gunzipSync(readFileSync('study/assets/study.json.gz')))
  const r = bundle.runs.find((v) => v.id === 'native-302-302-302-base')
  const j = r.series.findIndex((v) => v.t === 340),
    d = r.series[j]
  assert.equal(d.original[1][0], 1)
  assert.equal(d.tissue[1][0], 2)
  assert.equal(d.original[2][0], 2)
  assert.equal(d.saddle[0], 77 / 104)
  const q = bundle.xyz.findIndex((p) => p.join(',') === '48,0,36')
  const f = gunzipSync(readFileSync('study/assets/' + r.id + '.bin.gz'))
  const k = 4 * (q + j * bundle.xyz.length)
  assert.equal(f.readUInt16LE(k), 77)
  assert.equal(f.readUInt16LE(k + 2), 27)
  const net = JSON.parse(gunzipSync(readFileSync('study/assets/' + r.id + '.net.gz')))
  assert.deepEqual(nearFrc(bundle.xyz[q], net.nodes[j], net.edges), [1, 1, 1])
})
test('rewiring preserves identities, degree and tree; length change is measured', () => {
  for (const f of [301, 302]) {
    const original = build(f, 301)
    const id = (e) => [e.i, e.j].join(':')
    const degree = (s) =>
      s.nodes.map((_, i) => s.edges.filter((e) => e.i === i || e.j === i).length)
    const tree = (s) => s.edges.filter((e) => e.tree).map(id)
    const key = new Set(original.edges.map(id))
    const len = (s) => s.edges.reduce((d, e) => d + e.rest, 0)
    for (const seed of [301, 302]) {
      const rewired = new Organ({ rewireSeed: seed, motionSeed: 301 }, {}, {}, matched(f, 301))
      assert.deepEqual(states(rewired), states(original))
      assert.deepEqual(tree(rewired), tree(original))
      assert.deepEqual(degree(rewired), degree(original))
      assert.deepEqual(motion(rewired), motion(original))
      assert.equal(new Set(rewired.edges.map(id)).size, 492)
      assert.equal(rewired.edges.filter((e) => !key.has(id(e))).length, 48)
      assert(Math.abs(len(rewired) / len(original) - 1) < 0.023)
    }
  }
})
