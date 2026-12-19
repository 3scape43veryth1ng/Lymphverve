// Secondary observation tests. No change to the equations or cell trajectories.
import { maskPoints } from './mask.js'
import { reader } from './probes.js'
import { readFileSync as read, writeFileSync as write, mkdirSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { csv } from '../atlas/data.js'
const tests = {
  original: {},
  faces: { faces: true },
  shiftX: { shift: [6, 0, 0] },
  shiftY: { shift: [0, 6, 0] },
  shiftZ: { shift: [0, 0, 6] },
  shiftXYZ: { shift: [6, 6, 6] },
  R28: { R: 28, bMin: Math.round(50 * (28 / 32) ** 3) },
  R36: { R: 36, bMin: Math.round(50 * (36 / 32) ** 3) },
}
mkdirSync('study/results', { recursive: true })
const rows = []
for (const seed of [301, 302]) {
  const dir = 'study/raw/native-' + [seed, seed, seed, 'base'].join('-') + '/'
  const last = {}
  for (let t = 0; t <= 420; t += 10) {
    const { rows: cells, net } = JSON.parse(gunzipSync(read(dir + t + '.json.gz')))
    const sites = [],
      frc = [],
      labels = []
    for (const [v, x, y, z] of cells) {
      const p = { id: sites.length, x: 0.36 * x, y: 0.36 * y, z: 0.36 * z }
      if (v < 2) {
        sites.push(p)
        labels.push(v)
      }
      if (v === 4) frc.push({ ...p, fdc: net[frc.length][0] })
    }
    for (const [key, options] of Object.entries(tests)) {
      const base = reader({ s: 0.36, sites, frc }, options)
      for (const [view, a] of [
        ['all', base],
        ['tissue', maskPoints(base)],
      ]) {
        const index = key + view
        if (last[index]) Object.assign(a, last[index])
        const output = a.sample(labels)
        const { last: next, steps, tracks } = a
        last[index] = { last: next, steps, tracks }
        const m = output[1].measures
        rows.push({
          seed,
          t,
          view,
          key,
          r: options.R ?? 32,
          minB: options.bMin ?? 50,
          cut: 70,
          ...m,
        })
      }
    }
  }
}
write('study/results/grid-sensitivity.csv', csv([Object.keys(rows[0]), ...rows.map(Object.values)]))
console.table(
  rows
    .filter((e) => e.t === 360)
    .map(({ seed, view, key, count, pairs, minutes }) => ({
      seed,
      view,
      key,
      count,
      pairs,
      minutes,
    })),
)
