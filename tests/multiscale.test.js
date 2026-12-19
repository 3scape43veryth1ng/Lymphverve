import { test } from 'node:test'
import assert from 'node:assert/strict'
import { Hybrid, configure, run } from '../v13/engine.js'
import { Axis } from '../v13/transport.js'
import { profiles, validateAtlas, panel } from '../v13/biology.js'
import { transfer } from '../v13/transfer.js'
import { grid8 as g, M } from '../organ/anatomy.js'
import { check } from '../v12/engine.js'
const F = { F: 301, traffic: 402, M: 401, hours: 1 }
test('reference excludes held-out cells, has a paired coordinate table and rejects invalid measurements', () => {
  const lib = validateAtlas(profiles)
  assert.equal(lib.spots.length, 369)
  assert.equal(lib.profiles.length, 4043)
  assert.ok(lib.profiles.every((row) => row[0].endsWith('-2')))
  assert.equal(profiles.info.inventory, 547)
  assert.equal(profiles.info.structures, 136)
  assert.throws(() => validateAtlas({ ...profiles, spots: [[0, 0, -1]] }))
  assert.throws(() =>
    validateAtlas({ ...profiles, profiles: [profiles.profiles[0], profiles.profiles[0]] }),
  )
  assert.throws(() => configure({ nodes: 0 }))
  assert.throws(() => configure({ stepSeconds: 0 }))
  assert.throws(() => configure({ repertoire: 2, epitope: 4 }))
})
test('implicit advection and diffusion are nonnegative, conservative and use the solved flow direction', () => {
  const c = new Float64Array(M)
  const u = new Float64Array(g.L)
  const k = Math.floor(g.L / 2)
  u[k] = 0.7
  c[g.i[k]] = 1
  new Axis({ u }, 11.52, 0, 60, g.axes[k]).apply(c)
  assert.ok(c[g.j[k]] > 0.5)
  assert.ok(Math.abs(c[g.i[k]] + c[g.j[k]] - 1) < 1e-12)
  for (let i = 0; i < 20; i++)
    for (let d = 0; d < 3; d++) new Axis({ u }, 11.52, 3.4, 60, d).apply(c)
  assert.ok(c.every((v) => v >= 0))
  assert.ok(Math.abs(c.reduce((a, x) => a + x, 0) - 1) < 1e-12)
  const flat = new Float64Array(M)
  for (const i of g.active) flat[i] = 1
  for (let d = 0; d < 3; d++) new Axis({ u: new Float64Array(g.L) }, 11.52, 4, 60, d).apply(flat)
  assert.ok(g.active.every((i) => Math.abs(flat[i] - 1) < 1e-12))
})
test('all systemic compartments conserve both lineages and branches remain connected', () => {
  const m = new Hybrid(F)
  const first = m.census()
  assert.ok(first.spleenT > 0 && first.elsewhereB > 0 && first.border > 0 && first.ifz > 0)
  assert.equal(first.GCB, 0)
  assert.ok(!('pattern' in m.cfg))
  assert.ok(!m.slots.some((p) => 'score' in p))
  for (let i = 0; i < 65; i++) m.step()
  const end = m.census()
  check(end, first)
  assert.equal(end.Tfh + end.plasma + end.GCB, 0)
  assert.ok(end.soluteResidual < 1e-10)
  assert.ok(end.offeredT > end.admitT)
  assert.ok(m.system.wait.every(([, v]) => v >= 1 && v < 8))
  const e = m.sprouts
  for (let i = 0; i < 20 && !e.born; i++) e.spawn(e.roots[0], 0)
  assert.ok(e.edges.length)
  e.update(m)
  assert.ok(m.slots.some((p) => p.wall < p.baseWall))
  assert.ok(e.paint.some((v) => v > 0))
})
test('a daughter born inside is a first resident, not an HEV entry or a prior trip by its parent', () => {
  const m = new Hybrid({ ...F, nodes: 1, spleen: 0 })
  const parent = m.occ.find(Boolean)
  const a = { ...parent, id: ++m.serial, entered: 5, firstTouch: 7, departed: 2, visits: 5 }
  m.bio.daughter(m, a)
  assert.equal(a.visits, 1)
  assert.equal(a.entered, null)
  assert.equal(a.firstTouch, null)
  assert.equal(a.departed, null)
  m.minute = 120
  m.system.leave(m, a, false)
  assert.equal(m.system.visits.length, 0)
  m.minute = 245
  a.stopped = 243
  m.system.admit(m, a)
  assert.equal(m.system.stats[a.kind].direct, 1)
  assert.equal(m.system.stats[a.kind].returned, 1)
  assert.equal(a.clone, parent.clone)
  assert.deepEqual(m.system.peripheral, [[0, 0]])
})
test('Tfh and GC B states are seeded only for experienced tissue and do not require fixed zones', () => {
  const m = new Hybrid({ ...F, pattern: 'experienced' })
  const c = m.census()
  assert.ok(c.Tfh > 0 && c.GCB > 0)
  assert.equal(c.tfhBorn + c.gcBorn, 0)
  const a = m.occ.find((x) => x?.fate === 'GC B')
  const estimates = transfer(
    { genes: profiles.genes, markers: panel },
    m.bio.scores(a),
    profiles.profiles[a.profile],
  )
  assert.equal(estimates.length, 35)
  assert.ok(estimates.every((x) => Number.isFinite(x.value) && x.error >= 0))
  assert.ok(m.bio.scores(a).every((x) => x >= 0 && x <= 1))
})
test('a short run with no alternate organs is reproducible and resolves all traffic budgets', () => {
  const opt = { ...F, nodes: 1, spleen: 0 }
  const a = run(opt),
    b = run(opt)
  assert.deepEqual(a.rows, b.rows)
  assert.deepEqual(a.tracking, b.tracking)
  assert.ok(a.rows.every((r) => r.elsewhereT + r.elsewhereB + r.spleenT + r.spleenB === 0))
  assert.ok(
    a.snapshots[0].rows.every(
      (r, i) => r.length === 8 + panel.length && a.snapshots[0].details[i].length === 10,
    ),
  )
})

test('early profiles affect only new emigrants and preserve identities across visits and division', () => {
  const early = new Hybrid({ ...F, early: 1 })
  const old = new Hybrid(F)
  const ids = (m) => m.occ.filter(Boolean).map((a) => [a.id, a.profile, a.kind])
  assert.deepEqual(ids(early), ids(old))
  const eligible = early.bio.path.early
  assert.deepEqual(Object.fromEntries(Object.entries(eligible).map(([k, v]) => [k, v.length])), {
    CD4: 120,
    CD8: 80,
    B: 133,
  })
  for (const t of [0, 1]) {
    const a = early.circuit.maturing[t][0]
    early.bio.assign(a)
    assert.ok(eligible[a.kind].includes(a.profile))
    const id = a.profile
    const [start, projected] = early.bio.pathRecord(a)
    assert.equal(start, projected)
    a.resident = 6000
    assert.equal(early.bio.pathRecord(a)[1], start)
    a.act = 0.96
    a.eff = 0.8
    a.cycle = 0.7
    a.visits = 1
    const shifted = early.bio.pathRecord(a)[1]
    assert.ok(shifted > start)
    early.system.offer(early, a)
    assert.equal(a.profile, id)
    assert.equal(early.bio.pathRecord(a)[1], shifted)
    const child = { ...a, id: ++early.serial, origin: 'division' }
    early.bio.daughter(early, child, a)
    assert.equal(child.parentID, a.id)
    assert.equal(child.profile, id)
    assert.equal(child.clone, a.clone)
    a.act = a.eff = a.cycle = 0
    assert.equal(early.bio.pathRecord(a)[1], start)
  }
  assert.throws(() => configure({ early: 2 }))
})
test('a missing reference is not called early and single-cell replay keeps the time and parent fields', () => {
  const copy = structuredClone(profiles)
  for (const row of copy.profiles) if (row[1] === 'B') row.fill(0, 4)
  assert.throws(() => new Hybrid({ ...F, early: 1 }, copy), /No eligible resting B/)
  const r = run({ ...F, early: 1 })
  assert.equal(r.snapshots.at(-1).details[0].length, 14)
  assert.equal(r.tracking.arrivals.length, r.rows.at(-1).admitT + r.rows.at(-1).admitB)
  assert.ok(r.tracking.arrivals.every((a) => a[7] === a[8]))
})
