import { withArchive } from './fixture.js'
import { test } from 'node:test'
import assert from 'node:assert/strict'
import fs from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { parseText, detect, loadTable, quoteCSV, csv } from '../atlas/data.js'
import {
  calibrate,
  defaults,
  reference,
  predictor,
  spatialView,
  spatialWeight,
} from '../atlas/integrate.js'
import {
  grid,
  area,
  axial,
  center,
  compute,
  sectionStats,
  inSlice,
  spotSize,
  slice,
  winner,
} from '../atlas/hex.js'
import { live, validateParameters } from '../atlas/live.js'
const read = (s, options = {}) => {
  const t = parseText(s)
  return loadTable(t, { ...detect(t.header), ...options })
}
const fromExample = (name) => read(fs.readFileSync('atlas/examples/' + name + '.csv', 'utf8'))
const [sc1, sc2] = fromExample('sc_mouse')
const [vis] = fromExample('visium_pbs')
const [stromal] = fromExample('rodda')
const settings = { bt: true, frc: true, spatial: true, blend: 0.5 }
const data = [sc1, sc2, vis, stromal]
const ref = reference(data)
const near = (a, b, t = 1e-10) => assert.ok(Math.abs(a - b) < t, a + ' vs ' + b)
test('annotated tables retain original names, sample boundaries and quotes', () => {
  const x = read(
    '\uFEFFbarcode,orig.ident,annotation,x_um,y_um\r\n1,a,"T, helper",-1,8\r\n1,b,"T ""rest""",1e1,0',
  )
  assert.deepEqual(
    x.map((d) => d.sample),
    ['a', 'b'],
  )
  assert.equal(x[1].rows[0].label, 'T "rest"')
  assert.equal(x[1].rows[0].x, 10)
  assert.equal(x[0].mapping['T, helper'], 'Other')
  assert.equal(quoteCSV('=1+1'), "'=1+1")
  assert.equal(
    parseText(
      csv([
        ['id', 'name'],
        ['a', 'b, c'],
      ]),
    ).rows[0][1],
    'b, c',
  )
  const txt = 'bc\tkind\txcoord\tycoord\nq\tB\t1\t2'
  const [u] = read(txt, {
    kind: 'cell',
    fields: { id: 'bc', label: 'kind', x: 'xcoord', y: 'ycoord' },
    norm: 'none',
  })
  assert.equal(u.rows[0].id, 'q')
})
test('malformed data are rejected rather than zero-filled', () => {
  for (const s of [
    'id,cell_type,x,y\n1,B,0,2\n1,B,3,4',
    'id,cell_type,x,y\n1,B,,2',
    'id,cell_type,total,Cd3d\n1,B,5,6',
    'id,cell_type,Cd3d\n1,T,-3',
    'id,cell_type\n1,"x',
    'id,cell_type,cd3d,Cd3d\n1,B,0,1',
    'id,x,y\n1,2,3',
    'cell_type,n_cells\nB,0.2',
  ])
    assert.throws(() => read(s))
})
test('counts, CP10K, log1p and unequal cell counts give sample-balanced means', () => {
  const [a, b] = read('id,sample,cell_type,total,Cd3d\n1,a,T,100,1\n2,a,T,100,3\n1,b,T,10,1')
  near(reference([a, b]).T.CD3D, 600)
  const [c] = read('id,cell_type,Cd3d\n1,T,' + Math.log1p(200), { norm: 'log' })
  near(reference([c]).T.CD3D, 200)
  const [d] = read('cell_type,n_cells,Cd3d\nT,4,10\nT,1,20', { norm: 'cp' })
  near(reference([d]).T.CD3D, 12)
  assert.deepEqual(reference([{ ...a, active: false }, { ...d, species: 'other' }, vis, stromal]), {})
})
test('calibration uses only eligible summaries, preserves settings when disabled', () => {
  const { parameters: p, target } = calibrate(data, settings)
  near(p.bShare, 0.5236231772597825)
  near(p.w19, defaults.w19)
  assert.deepEqual(p.ligands, defaults.ligands)
  assert.equal(sc1.rows.length + sc2.rows.length, 7235)
  assert.equal(vis.rows.length, 369)
  near(target.bShare, (2375 / 4233 + 1583 / 2392) / 2)
  for (const switches of [{ blend: 0 }, { bt: false, frc: false, spatial: false }])
    assert.deepEqual(calibrate(data, { ...settings, ...switches }).parameters, {})
  const alter = { ...vis, rows: vis.rows.map((r) => ({ ...r, x: 600 - r.x, y: 700 + 5 * r.y })) }
  assert.deepEqual(spatialWeight(alter), spatialWeight(vis))
  assert.deepEqual(
    calibrate(
      [
        { ...sc1, species: 'other' },
        { ...stromal, active: false },
      ],
      settings,
    ).parameters,
    {},
  )
  const [unweighted] = read('cell_type,Cd3d\nB,4\nT,6')
  assert.equal(calibrate([unweighted], settings).btRefs.length, 0)
})
test('mixed spots fit only compatible mouse references and retain uncertainty', () => {
  const v = spatialView(vis, ref)
  assert.deepEqual(v.pred.keys, ['B', 'T', 'DC', 'Mac', 'NK'])
  assert.equal(v.pred.genes.length, 24)
  assert.equal(v.items.filter((p) => p.weights.Unk).length, 20)
  const pitch = spotSize(v)
  near(pitch, 172.03)
  assert.equal(grid(v.items, pitch, v.origin).size, 369)
  for (const a of v.items)
    near(
      Object.values(a.weights).reduce((s, x) => s + x, 0),
      1,
    )
  for (const v of [{ typed: true }, { species: 'other' }, { kind: 'cell' }, { norm: 'relative' }])
    assert.equal(predictor({ ...vis, ...v }, ref), null)
  assert.equal(predictor(vis, { B: ref.B, T: ref.B }), null)
  const y = vis.genes.map(
    (g) => 0.85 * (ref.B[g.toUpperCase()] || 0) + 0.15 * (ref.T[g.toUpperCase()] || 0),
  )
  const f = v.pred.fit({ v: y })
  near(f.fractions.B, 0.85, 1e-5)
  assert.ok(f.error < 1e-6)
  assert.deepEqual(v.pred.fit({ v: y.map(() => 0) }).fractions, { Unk: 1 })
  const unavailable = compute(v, pitch, 'fdc', ref, '')
  assert.ok([...unavailable.bins.values()].every((b) => b.value === null))
})
test('a custom subtype remains visible after mapping to a parent type', () => {
  const [d] = read('id,x,y,cell_type\n1,1,1,My B\n2,2,2,My T')
  d.mapping['My B'] = 'B'
  d.mapping['My T'] = 'T'
  const v = spatialView(d, ref)
  const plot = compute(v, 10, 'native', ref, 'My B')
  assert.equal(plot.bins.size, 1)
  assert.equal([...plot.bins.values()][0].value, 0.5)
  assert.equal(v.pred, null)
})
test('hex geometry tiles negative and positive coordinates, boundaries are half open', () => {
  for (const p of [1, 12, 172.03]) {
    for (let q = -8; q <= 8; q++)
      for (let r = -8; r <= 8; r++) assert.deepEqual(axial(...center(q, r, p), p), [q, r])
    near(area(p), (Math.sqrt(3) * p * p) / 2)
  }
  assert.equal(winner({ B: 2, T: 2 }), 'tie')
  assert.equal(inSlice(-12, 0, 24), true)
  assert.equal(inSlice(12, 0, 24), false)
  assert.throws(() => grid([], 0))
})
withArchive('atlas/replay.b64')('adjacent slices partition 3D cells without dropping DC or counting occupied sites twice', () => {
  const [a, b] = JSON.parse(
    gunzipSync(Buffer.from(fs.readFileSync('atlas/replay.b64', 'utf8'), 'base64')),
  )
  const full = slice(b, 60, 'xy', 0, 1000)
  const ids = full.items.map((p) => p.id).sort()
  assert.equal(new Set(ids).size, ids.length)
  assert.equal(full.items.filter((p) => p.label === 'DC').length, b.geometry.dcs.length)
  assert.equal(full.items.filter((p) => p.node).length, b.geometry.frc.length)
  for (const ax of ['xy', 'yz', 'xz']) {
    const got = [-125, 125].flatMap((c) => slice(b, 60, ax, c, 250).items.map((p) => p.id)).sort()
    assert.deepEqual(got, ids)
  }
  const v = slice(b, 60, 'xy', 0, 24),
    bin = compute(v, 12, 'bt', ref, '')
  assert.equal(v.items.length, 2108)
  assert.equal(bin.bins.size, 276)
  assert.equal(
    [...bin.bins.values()].reduce((s, x) => s + x.n, 0),
    v.items.length,
  )
  assert.equal(a.frames[60].time, b.frames[60].time)
})
test('a new atlas and a count prior can change model input while geometry remains identical', () => {
  const [custom] = read(
    'cell_type,n_cells,Cxcl13\nB,70,0\nT,30,0\nCcl19hi TRC,1,4\nCcl19lo TRC,1,1\nMRC,1,4\nFDC,1,4',
  )
  const p = calibrate([custom], { ...settings, blend: 1 }).parameters
  assert.equal(p.bShare, 0.7)
  assert.deepEqual(p.ligands.Cxcl13, [1, 0.25, 1, 1])
  const f = (parameters) => {
    const out = {}
    live('strong', 301, 0, (x) => Object.assign(out, x), parameters)
    return out
  }
  const a = f(),
    b = f(p)
  assert.deepEqual(a.geometry.sites, b.geometry.sites)
  assert.deepEqual(a.geometry.dcs, b.geometry.dcs)
  assert.ok(b.geometry.summary.b0 > a.geometry.summary.b0)
  assert.notEqual(a.frame.nodes[0][1], b.frame.nodes[0][1])
  assert.throws(() => validateParameters({ bShare: 2 }))
  assert.throws(() => validateParameters({ ligands: {} }))
})

test('section statistics exclude empty B/T bins and use unique first-neighbor edges', () => {
  const [d] = read('id,x,y,cell_type\n1,0,0,B\n2,10,0,T\n3,20,0,B\n4,30,0,DC')
  const view = spatialView(d, ref)
  const { eligible, pooledBT, edges, moranI } = sectionStats(view, grid(view.items, 10))
  assert.equal(eligible, 3)
  assert.equal(edges, 2)
  near(pooledBT, 2 / 3)
  near(moranI, -1)
})
