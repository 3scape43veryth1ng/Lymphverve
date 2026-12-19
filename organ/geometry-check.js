import fs from 'node:fs'
import { gunzipSync } from 'node:zlib'
import assert from 'node:assert/strict'
import { grid8 as grid, radius2, distance } from './anatomy.js'
import { csv } from '../atlas/data.js'

const frames = JSON.parse(gunzipSync(Buffer.from(fs.readFileSync('organ/record.b64', 'utf8'), 'base64')))
const first = frames[0]
const lines = grid.lines.filter((l) => !['in', 'out', 'sinus'].includes(l.kind))
const linkID = (f) => f.links.map(([a, b]) => [f.net[a][3], f.net[b][3]])
const baseline = linkID(first)
assert.deepEqual(
  frames.map((f) => f.time),
  [0, 10800, 21600],
)
const output = frames.map((f) => {
  let exterior = 0,
    blood = 0,
    rmax = 0,
    minClearance = Infinity
  for (const a of f.rows) {
    const p = a.slice(2, 5).map((x) => x / f.scale),
      r = Math.sqrt(radius2(...p))
    rmax = Math.max(rmax, r)
    if (r > 1) exterior++
    // Exhaustive distance to all segments. Independent of nearest-voxel acceleration.
    let d = Infinity
    for (const line of lines) d = Math.min(d, distance(p, line.p) - line.r)
    if (d < 0) blood++
    minClearance = Math.min(minClearance, d * f.scale)
  }
  const net = new Map(first.net.map((a) => [a[3], a.slice(0, 3).map((x) => x / first.scale)]))
  const displacements = f.net.map((a) =>
    Math.hypot(...a.slice(0, 3).map((x, j) => x - net.get(a[3])[j] * f.scale)),
  )
  const nonaffine = displacements.reduce((a, b) => a + b, 0) / displacements.length
  assert.deepEqual(linkID(f), baseline)
  assert.equal(blood + exterior, 0)
  assert(Math.abs(nonaffine - f.stat.displacement_um) < 1e-8)
  assert(Math.abs((f.scale / first.scale) ** 3 - f.stat.volume) < 1e-10)
  assert(f.scale >= first.scale * 0.99 && f.scale <= first.scale * 1.16)
  return {
    seed: f.cfg.seed,
    seconds: f.time,
    N: f.rows.length,
    length_um: 700 * f.scale,
    volumeRatio: f.stat.volume,
    maxRelativeRadius: rmax,
    outsideCenters: exterior,
    bloodLumenCenters: blood,
    minCenterToVesselWall_um: minClearance,
    FRC: f.net.length,
    links: f.links.length,
    meanNonAffine_um: nonaffine,
    maxNonAffine_um: Math.max(...displacements),
  }
})
fs.writeFileSync('organ/geometry-check.csv', csv([Object.keys(output[0]), ...output.map(Object.values)]))
fs.writeFileSync('organ/geometry-check.json', JSON.stringify(output, null, 2))
console.log(
  output.map((x) => [x.seconds, x.N, x.outsideCenters, x.bloodLumenCenters, x.meanNonAffine_um]),
)
