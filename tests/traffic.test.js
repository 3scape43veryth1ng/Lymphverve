import assert from 'node:assert/strict'
import test from 'node:test'
import { cells, s, observed } from '../v14/model.js'
import { LocalNode, maps } from '../v15/model.js'
import { anatomyGLB } from '../v15/glb.js'
import { solid, radius2 } from '../v15/solid.js'
import { access } from '../v16/traffic.js'

const make = (opts = {}) =>
  new LocalNode(cells, { whole: true, traffic: true, seed: 301, site: 1, ...opts })
const sum = (a) => a.reduce((v, k) => v + k, 0)
const total = (m, k) => sum(m.traffic.events.map((e) => e[k]))

test('Added branches have a continuous route to medullary collectors, separated from SCS invaginations', () => {
  const ends = new Set(
    solid.lines
      .filter((l) => l.kind === 'medullary' || l.kind === 'sinus')
      .flatMap((l) => l.p.map((p) => p.join(','))),
  )
  const cortex = access.lines.filter((l) => l.kind === 'cortical')
  assert.equal(cortex.length, 84)
  assert.equal(access.lines.length - cortex.length, 10)
  for (const l of cortex) {
    assert.ok(ends.has(l.p.at(-1).join(',')))
    assert.ok(l.p.length >= 2)
    for (const p of l.p) {
      assert.ok(radius2(...p) < 0.96 ** 2)
      ends.add(p.join(','))
    }
  }
  const m = make()
  assert.equal(m.domain.lines.length, solid.lines.length + 94)
  const buf = Buffer.from(anatomyGLB(m))
  assert.ok(buf.includes('cortical') && buf.includes('trabecular'))
  assert.ok(Math.abs(access.fluid.audit.imbalance) < 1e-10)
  assert.ok(access.fluid.audit.maxCFL < 1 && access.fluid.audit.steadyResidual < 1e-10)
  assert.notDeepEqual(m.mesh.fluid.pressure, solid.fluid.pressure)
  assert.equal(access.detected.PTX3[0], 72)
  assert.equal(access.detected.CHST4[0], 77)
})
test('Receptor, S1P supply and flow act at distinct stages with exact cell and tracer accounting', () => {
  const m = make()
  m.pulse(1170)
  m.advance(60)
  assert.ok(total(m, 'drained') > 0 && total(m, 'withdrawn') > 0 && total(m, 'returned') > 0)
  assert.equal(
    total(m, 'crossed') - total(m, 'drained') - total(m, 'returned'),
    m.stage.filter((u, h) => u === 2 && m.alive[h]).length,
  )
  assert.equal(
    total(m, 'probes') - total(m, 'withdrawn') - total(m, 'crossed'),
    m.stage.filter((u, h) => u === 1 && m.alive[h]).length,
  )
  assert.equal(total(m, 'arrested'), m.counters.entered - m.counters.byPath[5])
  assert.equal(m.active, m.initial + m.counters.entered - m.counters.deaths - total(m, 'drained'))
  assert.equal(sum(m.density), m.active)
  assert.ok(Math.abs(sum(m.tracer) + m.mesh.lost - 1) < 1e-9)
  assert.notEqual(m.volumeRatio, 1)
  for (const opts of [{ receptor: 0 }, { lipid: 0 }, { rate: 0 }]) {
    const control = make(opts)
    control.advance(25)
    assert.ok(total(control, 'probes') > 0)
    assert.equal(total(control, 'drained'), 0)
    assert.equal(total(control, 'crossed') > 0, opts.rate === 0)
  }
})
test('Closing paracortical portals preserves collector access. PNAd perturbation targets HEV alone', () => {
  const a = make({ cortical: 0, pnad: 0 }),
    b = make(),
    shared = make({ sharedLEC: true })
  assert.deepEqual(a.xy, b.xy)
  assert.deepEqual(a.mesh.fluid, b.mesh.fluid)
  assert.ok(sum(a.traffic.access) > 0 && sum(a.traffic.access) < sum(b.traffic.access))
  assert.notDeepEqual(b.traffic.access, shared.traffic.access)
  assert.deepEqual(b.xy, shared.xy)
  a.advance(40)
  assert.ok(total(a, 'presented') > 0)
  assert.equal(total(a, 'arrested'), 0)
  assert.equal(a.counters.entered, a.counters.byPath[5])
  assert.equal(a.traffic.events[1].rolled, 0)
  const c = make({ open: false })
  c.advance(10)
  assert.equal(c.active, c.initial)
  assert.equal(total(c, 'probes'), 0)
  assert.equal(c.log.length, 0)
  assert.throws(() => make({ whole: false }))
  assert.throws(() => make({ receptor: -0.3 }))
})
test('Released cortical runs never consult initial zone assignments after construction', () => {
  const a = make(),
    b = make()
  a.advance(20)
  const arrays = [...maps.fields, ...s.abundance, s.regions, observed.B, observed.T, observed.GC]
  const saved = arrays.map((v) => v.slice())
  try {
    for (const x of arrays) x.fill(0)
    for (const p of b.priors)
      p.sample = () => {
        throw Error('Initial condition reused')
      }
    b.advance(20)
  } finally {
    arrays.forEach((v, j) => saved[j].forEach((x, i) => (v[i] = x)))
  }
  assert.deepEqual(a.xy, b.xy)
  assert.deepEqual(a.traffic.events, b.traffic.events)
  assert.deepEqual(a.mesh.lymph, b.mesh.lymph)
  assert.deepEqual(a.log, b.log)
  assert.deepEqual(a.fields, b.fields)
  assert.equal(a.volumeRatio, b.volumeRatio)
})
test('HEV entrants regain receptor response with tissue age. Contact suppression has the expected sign', () => {
  const m = make({ legacyEntry: true }),
    h = m.rows.length
  m.emit(1, m.supply[1][0])
  assert.equal(m.traffic.competence(m, h), 0)
  m.minute += 90
  const strength = m.traffic.competence(m, h)
  assert.ok(strength > 0)
  m.minute += 90
  assert.ok(m.traffic.competence(m, h) > strength)
  m.signal[h] = 1
  assert.ok(m.traffic.competence(m, h) < strength)
})
