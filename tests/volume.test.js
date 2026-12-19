import assert from 'node:assert/strict'
import test from 'node:test'
import { LocalNode, maps } from '../v15/model.js'
import { solid, surface, radius2, voxel } from '../v15/solid.js'
import { cells, s, observed } from '../v14/model.js'
import { anatomyGLB } from '../v15/glb.js'

const sum = (a) => a.reduce((v, k) => v + k, 0)
const make = (opts = {}) => new LocalNode(cells, { whole: true, site: 1, seed: 301, ...opts })

test('Whole-node voxels occupy a closed bean volume with connected inlets, branches and 3D hydraulic links', () => {
  assert.equal(solid.xy.length, 3991)
  assert.equal(solid.edges.length, 11014)
  for (const [j, v] of solid.xy.entries()) {
    assert.equal(voxel(...v), j)
    assert.ok(radius2(...v) < 0.95 ** 2)
  }
  for (const v of [-0.8, -0.2, 0.3, 0.9])
    assert.ok(Math.abs(radius2(...surface(Math.sqrt(1 - v * v), v, 0)) - 1) < 1e-10)
  for (let k = 0; k < 3; k++)
    assert.ok(solid.edges.some(([i, j]) => solid.xy[i][k] !== solid.xy[j][k]))
  assert.equal(solid.lines.filter((l) => l.kind === 'afferent').length, 4)
  assert.equal(solid.lines.filter((l) => l.kind === 'HEV').length, 20)
  assert.equal(solid.lines.filter((l) => l.kind === 'efferent').length, 1)
  const a = solid.fluid.audit
  assert.ok(Math.abs(a.imbalance) < 1e-10 && a.harmonicResidual < 1e-10 && a.maxCFL < 1)
  assert.ok(a.bloodToTissueSites > 0 && sum(solid.inlet) > 0)
})
test('Anatomical initialization is identical at a fixed seed. Erasing positional priors after initialization cannot steer released trajectories', () => {
  const a = make(),
    b = make()
  assert.ok(a.free && b.free)
  assert.equal(a.mesh.base, null)
  assert.deepEqual(a.xy, b.xy)
  assert.equal(a.volumeRatio, 1)
  assert.equal(
    a.mesh.displacement[2].some((v) => v !== 0),
    false,
  )
  a.advance(15)
  // Mutate the reference only after construction. No target labels or maps
  // should influence the dynamics after the initial day-zero sample.
  const arrays = [...maps.fields, ...s.abundance, s.regions, observed.B, observed.T, observed.GC]
  const snapshots = arrays.map((a) => a.slice())
  try {
    for (const array of arrays) array.fill(0)
    for (const prior of b.priors)
      prior.sample = () => {
        throw Error('Repeated initial draw')
      }
    b.advance(15)
  } finally {
    arrays.forEach((array, k) => snapshots[k].forEach((v, i) => (array[i] = v)))
  }
  assert.deepEqual(a.xy, b.xy)
  assert.deepEqual(a.fields, b.fields)
  assert.deepEqual(a.log, b.log)
  assert.deepEqual(a.mesh.enabled, b.mesh.enabled)
  assert.deepEqual(a.volumeRatio, b.volumeRatio)
})
test('Entry location depends on vessel geometry and all agents stay inside the moving capsule', () => {
  const a = make()
  for (let i = 0; i < 75; i++) {
    a.emit(1, 0)
    assert.ok(solid.hevDistance[a.spot[a.rows.length - 1]] < solid.pitch * 1.25)
    a.emit(5, 0)
    assert.ok(solid.inlet[a.spot[a.rows.length - 1]] > 0)
  }
  a.advance(40)
  for (let h = 0; h < a.rows.length; h++) {
    const pos = a.info(h).position.map((x) => x / a.scale)
    assert.ok(radius2(...pos) < 0.951 ** 2)
    assert.equal(a.spot[h], voxel(...pos))
  }
  assert.equal(a.active, a.initial + a.counters.entered - a.counters.exited - a.counters.deaths)
})
test('Bulk loading drives expansion, transport dilution and changes in speed without altering tracer mass', () => {
  const elastic = make({ open: false }),
    rigid = make({ open: false, compliant: false })
  for (const a of [elastic, rigid]) {
    for (let i = 0; i < 1400; i++) a.emit(1, 0)
    a.pulse(1703)
    a.advance(32)
    assert.ok(Math.abs(sum(a.tracer) + a.mesh.lost - 1) < 1e-10)
    assert.ok(a.fields.every((f) => f.every((v) => v >= 0 && Number.isFinite(v))))
  }
  assert.ok(elastic.volumeRatio > 1 && elastic.mesh.perfusion < 1)
  assert.equal(rigid.volumeRatio, 1)
  assert.notDeepEqual(elastic.xy, rigid.xy)
  assert.notDeepEqual(elastic.il7, rigid.il7)
  assert.ok(elastic.mesh.strain.some((v) => v > 0))
  assert.ok(elastic.mesh.displacement[2].some((v) => v !== 0))
  const sparse = make({ open: false })
  for (let i = 0; i < 1500; i++) sparse.remove(i)
  sparse.advance(18)
  assert.ok(sparse.volumeRatio < 1)
})
test('A whole-node snapshot stores separately addressable surfaces, vessels, scaffold and cells', () => {
  const a = make()
  const bytes = anatomyGLB(a),
    v = new DataView(bytes.buffer)
  assert.equal(v.getUint32(0, true), 0x46546c67)
  assert.equal(v.getUint32(8, true), bytes.length)
  const length = v.getUint32(12, true)
  const doc = JSON.parse(new TextDecoder().decode(bytes.slice(20, 20 + length)))
  const names = doc.meshes.map((m) => m.name)
  assert.ok(
    ['HEV', 'artery', 'vein', 'Capsule', 'FRC scaffold', 'Subcapsular sinus', 'Cells · B'].every(
      (n) => names.includes(n),
    ),
  )
  assert.equal(doc.buffers[0].byteLength + length + 28, bytes.length)
  assert.match(doc.asset.copyright, /Hyeonjun Jeon/)
})
test('Read-only B, T and GC-like fractions leave the next step unchanged', async () => {
  const { score } = await import('../v15/readout.js')
  const a = make(),
    b = make()
  const initial = score(a)
  assert.equal(initial.fields.length, 3)
  assert.ok(initial.fields.every((f) => f.every((x) => x >= 0 && x <= 1)))
  assert.equal(initial.values[2], null)
  a.advance(1)
  b.advance(1)
  assert.deepEqual(a.xy, b.xy)
  assert.deepEqual(a.mesh.released, b.mesh.released)
})
