// Post hoc follow-up of the 110-minute factorial arm. Reproduce all 37
// original time points before interpreting the additional 60 minutes.
import { Organ } from '../organ/engine.js'
import { matched } from './matched.js'
import { reader } from './probes.js'
import { maskPoints } from './mask.js'
import { saddle } from './scan.js'
import { csv } from '../atlas/data.js'
import { readFileSync, writeFileSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import assert from 'node:assert/strict'

const id = 'fixed-302-302-301-base'
const world = new Organ(
  { seed: 301, motionSeed: 301, quickContact: true },
  {},
  {},
  matched(302, 302),
)
const ten = {},
  fine = {},
  output = []
function get(ob, view, hist, dt, t, labels) {
  if (hist[view]) Object.assign(ob, hist[view])
  const a = ob.sample(labels)
  hist[view] = { last: ob.last, tracks: ob.tracks, steps: ob.steps }
  const s = saddle(ob.points, a[2].large)?.fraction ?? null
  for (const [k, v] of a.entries()) {
    const { count, candidate, pairs, minutes, joins, giant } = v.measures
    output.push({
      id,
      t,
      view,
      step_min: dt,
      cut: 65 + 5 * k,
      count,
      candidate,
      pairs,
      giant,
      joins,
      minutes: (minutes * dt) / 10,
      stable: +((minutes * dt) / 10 >= 120),
      saddle: s,
    })
  }
}
for (let t = 0; t <= 420; t++) {
  if (t % 10 === 0 || t >= 210) {
    if (t % 10 === 0 && t <= 360) {
      const snap = JSON.parse(gunzipSync(readFileSync('study/raw/' + id + '/' + t + '.json.gz')))
      assert.deepEqual(
        world.cells.map((c) => [c.t, c.x, c.y, c.z, c.uid, c.rad, c.i, c.r5, c.r7]),
        snap.rows,
      )
      assert.deepEqual(
        world.nodes.map((a) => [
          a.fdc,
          a.mrc,
          a.lt,
          a.tnf,
          a.traction,
          a.strain,
          a.cx,
          a.c19,
          a.c21,
          a.yap,
          a.degree,
        ]),
        snap.net,
      )
    }
    const sites = [],
      frc = [],
      labels = []
    for (const a of world.cells) {
      const p = { x: 0.36 * a.x, y: 0.36 * a.y, z: 0.36 * a.z }
      if (a.t < 2) {
        sites.push({ ...p, id: sites.length })
        labels.push(a.t)
      }
      if (a.t === 4) frc.push({ ...p, id: frc.length, fdc: a.fdc })
    }
    for (const [dt, hist] of [
      [10, ten],
      [1, fine],
    ]) {
      if (dt === 1 ? t < 210 : t % 10 !== 0) continue
      const ob = reader({ sites, frc, s: 0.36 })
      const obsTissue = maskPoints(ob)
      get(ob, 'all', hist, dt, t, labels)
      get(obsTissue, 'tissue', hist, dt, t, labels)
    }
    if (t % 10 === 0)
      console.log(
        t,
        output
          .filter((r) => r.t === t && r.view === 'tissue' && r.cut === 70)
          .map((x) => x.minutes),
      )
  }
  if (t < 420) for (let step = 0; step < 60 / world.dt; step++) world.step()
}
assert.equal(
  output.find((r) => r.t === 360 && r.view === 'tissue' && r.cut === 70 && r.step_min === 10)
    .minutes,
  110,
)
writeFileSync(
  'study/results/extension.csv',
  csv([Object.keys(output[0]), ...output.map(Object.values)]),
)
