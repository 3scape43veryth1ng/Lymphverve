import { withArchive } from './fixture.js'
import { test } from 'node:test'
import assert from 'node:assert/strict'
import { simulation } from '../boundary/replay.js'
import { components, transitions, verify, Assay } from '../boundary/assay.js'
import { Boundary } from '../boundary/model.js'
import { gunzipSync } from 'node:zlib'
import fs from 'node:fs'
import { graph } from '../boundary/scene.js'
import weights from '../boundary/spatial.json' with { type: 'json' }

test('PBS weights only, no Visium coordinates in movement rule', () => {
  assert.equal(weights.n, 369)
  assert.ok(Math.abs(weights.weights.Ccl19 + weights.weights.Ccl21a - 1) < 1e-10)
  assert.ok(weights.weights.Ccl19 > 0.52 && weights.weights.Ccl19 < 0.54)
  const src = fs.readFileSync('boundary/model.js', 'utf8')
  assert(
    !/assay|\.count\b|\.regions\b|pbs\.csv|\.detect\(/.test(src.replace('Boundary assay', 'Boundary')),
  )
})
test('no initialization differences, forced compartments or antigen pulses', () => {
  const s = simulation('v5', 307),
    t = simulation('strong', 307)
  assert.deepEqual(
    s.immune.map((c) => [c.uid, c.type, c.pos]),
    t.immune.map((c) => [c.uid, c.type, c.pos]),
  )
  assert.deepEqual(
    s.frc.map((a) => a.id),
    t.frc.map((a) => a.id),
  )
  assert(t.frc.every((a) => !a.fdc && !a.mrc && !a.lt && a.low === 1))
  assert(t.immune.every((c) => c.act === 0))
  assert.throws(() => new Boundary({ pulse: 1 }))
  assert(t.sites.every((p) => Math.abs(p.sources.reduce((u, q) => u + q[1], 0) - 1) < 1e-10))
  assert(t.frc.every((p) => Math.abs(p.regional.reduce((u, q) => u + q[1], 0) - 1) < 1e-10))
  assert(t.fields[0].every((v) => v >= 0) && t.fields[1].every((v) => v >= 0))
  assert(t.motionField.some((v) => v < 0))
})
test('detector is read-only and motion potentials stay separate from ligand values', () => {
  const a = simulation('strong', 47),
    b = simulation('strong', 47),
    an = new Assay(a)
  for (let i = 0; i < 30; i++) {
    if (i % 10 === 0) {
      const tags = new Int8Array(a.sites.length).fill(-1)
      for (const c of a.immune) tags[c.pos] = c.type
      an.sample(tags)
    }
    a.step()
    b.step()
  }
  assert.deepEqual(
    a.immune.map((c) => c.pos),
    b.immune.map((c) => c.pos),
  )
  assert.deepEqual(a.history, b.history)
  assert(a.fields[0].every((v) => v >= 0) && a.fields[1].every((v) => v >= 0))
  assert.equal(a.tot.tEver + a.tot.bEver, 0)
})
test('a transient one-probe neck can change count without proving fusion', () => {
  const chain = Array.from({ length: 29 }, (_, id) => ({
    id,
    x: 12 * id,
    y: 0,
    z: 0,
    fraction: id === 14 ? 0.71 : 0.85,
    links: [id - 1, id + 1].filter((q) => q >= 0 && q < 29),
  }))
  const split = components(chain, 0.75),
    joined = components(chain, 0.7)
  assert.equal(joined.large.length, 1)
  assert.equal(split.large.length, 2)
  const [u, v] = split.large
  assert.equal(transitions(split, joined).get(joined.large[0]).length, 2)
  assert(verify(u, v, [joined, joined, joined, joined]))
  assert(!verify(u, v, [joined, split, joined, joined]))
  assert.equal(split.giant, 0)
  assert.equal(joined.giant, 1)
})
withArchive('boundary/results/study.json')('matched runs from separate seeds; 10 h and 20 h never pooled', () => {
  const study=JSON.parse(fs.readFileSync('boundary/results/study.json','utf8'))
  const vs = study.validation.filter((x) => x.minute === 600 && x.cut === 70)
  for (const k of ['strong', 'local', 'v5'])
    assert.equal(new Set(vs.filter((x) => x.arm === k).map((x) => x.seed)).size, 12)
  assert.equal(vs.filter((x) => x.arm === 'strong' && x.stable).length, 3)
  assert.equal(vs.filter((x) => x.arm === 'strong' && x.giant).length, 0)
  assert.equal(vs.filter((x) => x.arm === 'v5' && x.giant).length, 5)
  assert(vs.every((x) => !x.stable || (x.minutes >= 120 && !x.giant && x.tracks120 >= 2)))
})
withArchive('boundary/replay.b64')('offline viewer agrees with observer connectivity at every frame and threshold', () => {
  const data = JSON.parse(
    gunzipSync(Buffer.from(fs.readFileSync('boundary/replay.b64', 'utf8'), 'base64')),
  )
  for (const d of data) {
    const { points } = graph(d.geometry)
    assert.equal(d.frames.length, 121)
    for (const f of d.frames) {
      for (const p of points) p.fraction = f.probes[p.id] / 1e4
      for (const [i, cut] of [0.65, 0.7, 0.75].entries()) {
        const a = components(points, cut)
        assert.equal(a.large.length, f.stats[i].count)
        assert.equal(a.share, f.stats[i].share)
      }
    }
  }
})
