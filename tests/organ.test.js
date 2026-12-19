import { withArchive } from './fixture.js'
import test from 'node:test'
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { grid8 as g, radius2, deform, inner, H, M } from '../organ/anatomy.js'
import { Organ, parameters, config, contactLaw, capacities } from '../organ/engine.js'
import { initial, typicalScale, density } from '../organ/seed.js'
import { defaults } from '../atlas/integrate.js'
import { flow, transport } from '../mouse/flow.js'
import { freeze, adapt, gridRows } from '../organ/frame.js'
import { slice } from '../atlas/hex.js'
import { sample } from '../organ/observer.js'
import { Dynamics, diffusion, cif } from '../organ/molecule.js'
import catalog from '../organ/kinases.json' with { type: 'json' }
import structures from '../organ/mouse-af.json' with { type: 'json' }
import { parseText } from '../atlas/data.js'
const seed = (init) => initial({ ...parameters, init }, typicalScale, defaults.bShare)
const close = (a, b, tol = 1e-8) => assert(Math.abs(a - b) < tol, a + ' != ' + b)

test('shape inverse, vascular surfaces, sinuses and pressure ports', () => {
  for (const p of [
    [0.4, -0.35, 0.6],
    [0.65, 0.5, 0.3],
    [-1, 0, 0],
    [1, 0, 0],
  ])
    close(
      radius2(...deform(...p)),
      p.reduce((a, b) => a + b * b, 0),
    )
  assert.equal(g.entry.length, 12)
  assert.equal(g.inlets.length + g.outlets.length + g.free.length, g.active.length)
  for (const v of [g.inlets, g.outlets, g.hev, g.med, g.scs, g.peri]) assert(v.length)
  assert(g.inlets.every((i) => g.port[i] === 1 && !g.blood[i]))
  for (const v of g.entry) assert(g.insideVessel(...v.p[6], g.at(...v.p[6])))
})
test('matched initialization fixes physical centres and FRC graph while permuting B/T only', () => {
  const [a, b, c] = ['access', 'shuffle', 'uniform'].map(seed)
  const points = (k) => k.cells.map((q) => [q.x, q.y, q.z])
  const lineage = (k) => k.cells.map((q) => q.t)
  assert.deepEqual(points(a), points(b))
  assert.notDeepEqual(lineage(a), lineage(b))
  assert.notDeepEqual(points(a), points(c))
  assert.deepEqual(a.edges, b.edges)
  assert.deepEqual(a.edges, c.edges)
  for (const x of [a, b, c]) {
    assert.equal(x.initial.N, x.cells.length)
    assert.equal(x.initial.meanDegree, 8)
    close(x.initial.density / 1e9, density, 1e-6)
    assert.equal(x.cells.filter((v) => v.t === 1).length, a.initial.nB)
    for (const v of x.cells) {
      assert(radius2(v.x, v.y, v.z) < inner ** 2)
      assert(!g.insideVessel(v.x, v.y, v.z, v.i))
      assert(!v.fdc && !v.mrc)
    }
  }
  for (const k of [0, 1])
    assert.equal(new Set(a.cells.filter((q) => q.t === k).map((q) => q.entry)).size, 12)
  assert.deepEqual(points(a), points(seed('access')))
})
test('hydraulic mass balance, linearity and zero-drive controls', () => {
  const s = new Organ()
  const f = s.fluid
  const v = f.hyd.influx
  assert(f.hyd.absorbed > 0 && f.balance < 1e-6)
  assert(f.hyd.err < 1e-6)
  s.set('mu', 3)
  close(f.hyd.influx, v / 2)
  s.set('absorb', 0)
  assert.equal(f.hyd.absorbed, 0)
  close(f.hyd.influx, f.hyd.outflux, 0.00001)
  s.set('dp', 0)
  assert.equal(f.hyd.influx, 0)
  assert.equal(f.hyd.max, 0)
  assert.throws(() => s.set('diff', -1))
  assert.throws(() => config({ init: 'mask' }))
})
test('diffusion conserves closed mass, advection and absorption remove tracer by net volume', () => {
  const h = H * 0.36,
    f = flow(g, 8, 0, 1, null, { spacing: h }),
    c = new Float64Array(M),
    w = c.slice()
  const total = () => c.reduce((a, b) => a + b, 0)
  c[g.active[600]] = 1
  for (let j = 0; j < 10; j++) transport(g, f, c, w, 8, 1, h)
  close(total(), 1)
  assert(Math.min(...c) >= 0)
  f.scale(15, 1)
  c.fill(0)
  for (const i of g.active) c[i] = 1
  transport(g, f, c, w, 0, 0.01, h)
  close(total(), g.active.length - (0.01 * (f.outflux + f.absorbed)) / h ** 3, 1e-6)
})
test('dynamics use evolving drag, reversible CCL21 exchange, live FRC mechanics and transport', () => {
  const sim = new Organ(),
    f = sim.fluid
  const drag = f.K.slice(),
    traces = f.traces.map((t) => t.p.slice())
  for (let i = 0; i < 17; i++) sim.step()
  assert.equal(f.updates, 2)
  assert.notDeepEqual(f.K, drag)
  assert.notDeepEqual(
    f.traces.map((t) => t.p),
    traces,
  )
  assert(f.bound.some((x) => x > 0))
  for (const a of f.c) assert(a.every((v) => Number.isFinite(v) && v >= 0))
  const s = sim.metrics()
  assert(
    s.displacement_um > 0 && sim.edges.some((e) => e.rest !== e.d) && s.contact > 0 && s.adhesive > 0,
  )
  assert.equal(s.N, sim.initial.N + s.entered - s.exited)
  assert(s.fluxError < 1e-6)
  for (const q of sim.cells) assert(!g.insideVessel(q.x, q.y, q.z, q.i))
  assert(contactLaw(-1, 0.5) > 0 && contactLaw(0.9, 0.5) < 0 && contactLaw(3, 1) === 0)
})
test('fixed stroma, no trafficking or secretion, no external drift or tracer diffusion', () => {
  const sim = new Organ({ elastic: 0, traffic: 0, adh: 0, source: 0, dp: 0, diff: 0 })
  const before = structuredClone(sim.fluid.traces)
  for (let i = 0; i < 8; i++) sim.step()
  const s = sim.metrics()
  assert.equal(s.displacement_um, 0)
  assert.equal(s.volume, 1)
  assert.equal(s.entered + s.exited, 0)
  assert.equal(s.adhesive, 0)
  assert.equal(s.N, sim.initial.N)
  assert.deepEqual(sim.fluid.traces, before)
  assert(sim.fluid.c.every((a) => a.every((v) => v === 0)))
})
test('mouse RNA prior can be overridden. Hex sections preserve positions and unique IDs', () => {
  const sim = new Organ({}, { bShare: 0.3 }, { T: { LCK: 0 } })
  assert.equal(sim.capacity[0][2], 0)
  assert(capacities()[0][2] > 0)
  close(sim.initial.nB / (sim.initial.nB + sim.initial.nT), 0.3, 0.001)
  const f = freeze(sim),
    view = adapt(f),
    p = slice(view, 0, 'xy', 0, 24)
  assert(p.items.length > 0)
  assert.deepEqual(
    p.items.map((x) => x.id),
    view.organic.filter((a, j) => f.rows[j][4] >= -12 && f.rows[j][4] < 12).map((a) => a.id),
  )
  assert.equal(new Set(p.items.map((a) => a.id)).size, p.items.length)
  assert.equal(gridRows(f).length, g.active.length + 1)
  const observed = sample(sim)
  assert(observed.measures.every((m) => m.stable === 0))
})
test('packet model uses representative volumes and disables single-cell assay', () => {
  const a = new Organ({ length: 1000 })
  close(a.mass, (1000 / 252) ** 3)
  assert.equal(sample(a), null)
  assert(freeze(a).packet > 3)
})
test('AlphaFold mouse backbone records, charge and fluctuating solvent are active', () => {
  assert.equal(catalog.rows.length, 547)
  assert.equal(catalog.info.matched, 406)
  const ids = new Set(catalog.rows.map((r) => r.accession))
  assert(structures.length >= 136)
  for (const p of structures) {
    assert(ids.has(p.uid))
    assert.equal(p.seq.length, p.confidence.length)
    assert.equal(p.xyz.length, p.seq.length)
  }
  const fold = structures.find((p) => p.uid === 'P63085')
  const x = new Dynamics(fold),
    y = new Dynamics(fold),
    z = new Dynamics(fold)
  for (let i = 0; i < 80; i++) {
    x.step()
    y.step()
    z.step({ probe: -1 })
  }
  assert.deepEqual(x.p, y.p)
  assert.notDeepEqual(z.p, x.p)
  assert(x.stats().centered_RMS_A > 0 && x.stats().centered_RMS_A < 3)
  close(diffusion(3, 2), diffusion(3, 1) * 0.5)
  const raw =
    '_entry.id AF-P63085-F1\n_ma_target_ref_db_details.db_accession P63085\n_ma_target_ref_db_details.ncbi_taxonomy_id 10090\n' +
    [
      'group_PDB',
      'label_atom_id',
      'label_seq_id',
      'label_comp_id',
      'Cartn_x',
      'Cartn_y',
      'Cartn_z',
      'B_iso_or_equiv',
    ]
      .map((x) => '_atom_site.' + x)
      .join('\n') +
    '\n' +
    fold.xyz.map((p, j) => 'ATOM CA ' + (j + 1) + ' ALA ' + p.join(' ') + ' 80').join('\n')
  assert.deepEqual(cif(raw, catalog.rows).xyz, fold.xyz)
  assert.throws(() => cif(raw.replace('10090', '9606'), catalog.rows))
})
withArchive('organ/record.b64')('packaged runs reproduce summary, all long time points and replay snapshots', () => {
  const get = (f) => readFileSync(new URL('../organ/' + f, import.meta.url), 'utf8')
  const archive = JSON.parse(gunzipSync(Buffer.from(get('record.b64'), 'base64')))
  assert(archive.every((f) => f.cfg.guard === true))
  assert.deepEqual(
    archive.map((f) => f.time),
    [0, 10800, 21600],
  )
  const audit = parseText(get('results.csv'))
  assert.equal(audit.rows.length, 25)
  for (const seed of [301, 302])
    for (const init of ['access', 'shuffle', 'uniform']) {
      const { header, rows } = parseText(get('long-' + init + '-' + seed + '.csv'))
      assert.equal(rows.length, 111)
      for (const row of rows) {
        const value = (k) => +row[header.indexOf(k)]
        assert(value('fluxError') < 1e-6)
        assert(value('peakOverlap') < 0.29)
        assert.equal(value('N'), +rows[0][header.indexOf('N')] + value('entered') - value('exited'))
        assert.equal(value('stable'), +(value('minutes') >= 120))
        const f = archive.find((q) => q.time === value('time_s'))
        if (seed === 301 && init === 'access' && f) {
          assert.equal(value('N'), f.rows.length)
          close(value('within20_pp'), f.stat.within20_pp)
          assert.equal(value('minutes'), f.assay[(value('cut') - 65) / 5].minutes)
        }
      }
    }
})

import { firstPassage, mobility } from '../organ/mobility.js'
test('first passage probabilities vary monotonically with viscosity and integrate to the diffusion mean', () => {
  const p = structures.find((q) => q.uid === 'P63085')
  const m = mobility(p, { R: 3, mu: 2.5 }),
    n = mobility(p, { R: 3, mu: 5 })
  close(m.D_um2_s, 2 * n.D_um2_s)
  assert(m.probability > n.probability)
  assert.equal(firstPassage(m.D_um2_s, 3, 0), 0)
  let mean = 0,
    last = 0
  for (let i = 0; i <= 30000; i++) {
    const hit = firstPassage(m.D_um2_s, 3, i * 0.00005)
    assert(hit >= last - 1e-12 && hit <= 1)
    last = hit
    mean += (1 - hit) * 0.05 * (i ? 1 : 0.5)
  }
  close(mean, m.meanTransit_ms, 1e-6)
  assert.equal(mobility(p).meanTransit_ms, null)
})
test('wall lock collision rolls back to a valid pair without changing lineages or total cells', () => {
  const s = new Organ()
  const [a, b] = s.cells.filter((q) => q.t === 1).slice(0, 2)
  const orig = [a.x, a.y, a.z]
  for (const q of s.cells) {
    q.prevX = q.x
    q.prevY = q.y
    q.prevZ = q.z
  }
  a.x = b.x + 0.01
  a.y = b.y
  a.z = b.z
  s.time = 2
  s.pairs()
  assert(s.maxOver > 0.9)
  s.rejectDeep()
  assert.deepEqual([a.x, a.y, a.z], orig)
  assert.equal(s.cells.length, s.initial.N)
  assert(s.maxOver < 0.29 && s.rejected === 2)
})
test('slice boundary comes from the physical capsule and vessels are clipped by the section thickness', () => {
  const model = new Organ(),
    vol = adapt(freeze(model))
  const cut = slice(vol, 0, 'xy', 0, 12)
  const kinds = new Set(cut.segments.map((r) => r.kind))
  for (const k of ['capsule', 'scs', 'frc', 'vein', 'hev', 'artery', 'sinus']) assert(kinds.has(k))
  for (const l of cut.segments.filter((l) => l.kind === 'capsule')) {
    for (const [y, x] of l.points) close(radius2(x / model.scale, y / model.scale, 0), 1, 0.002)
  }
  const empty = slice(vol, 0, 'yz', 2000, 15)
  assert.equal(empty.segments.length, 0)
  assert.equal(empty.items.length, 0)
})
