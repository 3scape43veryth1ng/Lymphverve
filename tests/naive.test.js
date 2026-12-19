import { withArchive } from './fixture.js'
import { test } from 'node:test'
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'
import { Model, phase } from '../naive/model.js'
import { Experiment, Observer } from '../naive/observer.js'
import { arms } from '../naive/design.js'
import { reference, median, packing } from '../naive/tissue.js'
const model = (options) => new Model({ normal: true, depth: 8, size: 0.84, ...options })
function check(s) {
  assert.equal(s.occ.filter(Boolean).length, s.summary.cellCount)
  assert.equal(s.cells.length, s.summary.cellCount + s.tot.entered)
  assert.equal(s.tot.left, s.tot.entered)
  for (const c of s.cells)
    if (!c.left) {
      assert.equal(c, s.occ[c.pos])
      if (c.partner) {
        assert.ok(s.sites[c.pos].near.includes(c.partner.pos))
        assert.equal(c.partner.partner, c)
        assert.notEqual(c.type, c.partner.type)
      }
      for (const k of ['bcl6', 'prdm', 'irf', 'act', 'help', 'stim', 'support', 'icos', 'il21', 'cd40'])
        assert.ok(c[k] >= 0 && c[k] <= 1, k)
    }
  for (const a of s.frc) {
    assert.ok(Math.abs(a.fdc + a.mrc + a.high + a.low - 1) < 1e-9)
    assert.ok(a.links.every((q) => q.links.includes(a)))
    assert.ok(a.antigen >= 0)
  }
}
test('All lymphocytes are naive, including new entrants. No preassigned stromal regions.', () => {
  const s = model({ pulse: 0 })
  assert.ok(s.frc.every((a) => a.low === 1 && a.fdc === 0))
  assert.ok(s.immune.every((c) => phase(c) === 0))
  const e = new Experiment(s)
  assert.equal(s.history[0].candidate, 0)
  for (let i = 0; i < 60; i++) e.step()
  assert.ok(s.tot.entered > 0)
  assert.ok(s.immune.every((c) => phase(c) === 0 && c.contact === 0 && c.first < 0 && c.act === 0))
  assert.ok(s.dcs.every((c) => c.load === 0 && c.present === 0))
  check(s)
})
test('Density from DAPI or Xenium, separate connected FRC and transport graphs', () => {
  for (const [normal, area, depth] of [
    [true, median(packing.rows.map((r) => r.areaDensity)), 8],
    [false, reference.density, 14],
  ]) {
    const s = model({ normal, depth })
    assert.ok(Math.abs(s.summary.density / ((1000 * area) / depth) - 1) < 0.001)
    assert.ok(s.summary.frcNN > 14 && s.summary.frcNN < 21)
    assert.equal(s.summary.degree, 8)
    assert.ok(Math.abs(s.summary.pipeDegree - reference.conduitDegree) < 0.02)
    for (const k of ['links', 'pipes']) {
      const seen = new Set([s.frc[0]])
      for (const q of seen) q[k].forEach((n) => seen.add(n))
      assert.equal(seen.size, s.frc.length)
    }
    check(s)
  }
})
test('The onset is external. Paired pre-onset trajectories match exactly, observers consume no motion randomness.', () => {
  const a = model({ stim: 30 }),
    b = model({ pulse: 0, stim: 30 })
  const e = new Experiment(a)
  for (let i = 0; i < 30; i++) {
    e.step()
    b.step()
  }
  assert.deepEqual(
    a.cells.map((c) => c.pos),
    b.cells.map((c) => c.pos),
  )
  assert.ok(a.dcs.every((d) => !d.present))
  const before = JSON.stringify(a.metrics())
  e.ob.permutation(5)
  assert.equal(JSON.stringify(a.metrics()), before)
  for (let i = 0; i < 50; i++) e.step()
  assert.ok(a.dcs.some((d) => d.present > 0.05))
  assert.ok(a.immune.some((c) => c.act > 0.03))
  check(a)
})
test('When DC presentation and B uptake are disabled, antigen alone does not set cell fates', () => {
  const s = model({ dc: 0, bcr: 0, stim: 0 })
  for (let i = 0; i < 40; i++) s.step()
  assert.ok(s.frc.some((a) => a.antigen > 0))
  assert.ok(s.immune.every((c) => c.act === 0 && phase(c) === 0))
  assert.equal(s.tot.bonds, 0)
  check(s)
})
test('No activation by a spatial observer. Synthetic compact B ball passes persistence only on fourth sample.', () => {
  const s = model({})
  const d = new Observer(s)
  for (const c of s.immune) {
    const { x, y, z } = s.sites[c.pos]
    c.type = +((x + 30) ** 2 + y * y + z * z < 42 ** 2)
  }
  for (let i = 0; i < 3; i++) assert.equal(d.read().persistent, 0)
  assert.ok(d.read().persistent > 0)
  assert.ok(s.immune.every((c) => phase(c) === 0))
})
test('Invalid geometry and invalid interventions are rejected', () => {
  assert.throws(() => new Model({ depth: 0 }))
  assert.throws(() => new Model({ seed: -5 }))
  assert.throws(() => new Model({ bcr: 0.1 }))
})
withArchive('naive/results/end.csv')('Archived trajectories cover both calibrations, all arms and seeds', () => {
  const [h, ...r] = readFileSync(new URL('../naive/results/end.csv', import.meta.url), 'utf8')
    .trim()
    .split(/\r?\n/)
  const head = h.split(',')
  assert.equal(r.length, 168)
  const rows = r.map((row) =>
    Object.fromEntries(row.split(',').map((v, i) => [head[i], i === 0 ? v : +v])),
  )
  assert.equal(new Set(rows.map((a) => a.arm + '/' + a.seed)).size, 168)
  for (const k of Object.keys(arms)) {
    const sample = rows.filter((r) => r.arm === k)
    assert.equal(sample.length, 6)
    for (const q of sample) {
      assert.ok(q.entered === q.left && q.minute === 600)
      if (arms[k][1].pulse === 0)
        assert.equal(q.tEver + q.bEver + q.bonds + q.tfh + q.effT + q.gcB + q.plasma, 0)
      if (k.endsWith('noPair')) assert.equal(q.bonds, 0)
      if (k.endsWith('noDC')) assert.equal(q.tEver, 0)
      if (k.endsWith('noBCR')) assert.equal(q.bEver, 0)
    }
  }
})
