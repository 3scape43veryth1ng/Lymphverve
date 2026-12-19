import { reader } from './probes.js'
import { maskPoints } from './mask.js'
import { saddle } from './scan.js'
import {
  readFileSync as read,
  writeFileSync as write,
  existsSync,
  readdirSync,
  mkdirSync,
} from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { csv } from '../atlas/data.js'
const toPoint = (q) => [q.x, q.y, q.z]
export function scanMask(id) {
  const base = 'study/raw/' + id + '/'
  const meta = JSON.parse(read(base + 'meta.json', 'utf8'))
  if (!existsSync(base + meta.duration + '.json.gz')) return
  const legacy = meta.mode === 'native' && meta.F === meta.M
  const tlist = readdirSync(base)
    .filter((v) => v.endsWith('.json.gz'))
    .map((v) => Number(v.split('.')[0]))
    .sort((a, b) => a - b)
  const series = [],
    hist = {}
  for (const t of tlist) {
    const { rows, net } = JSON.parse(gunzipSync(read(base + t + '.json.gz')))
    const sites = [],
      frc = [],
      labels = []
    for (const [v, x, y, z] of rows) {
      const p = { id: sites.length, x: 0.36 * x, y: 0.36 * y, z: 0.36 * z }
      if (v < 2) {
        sites.push(p)
        labels.push(v)
      }
      if (v === 4) frc.push({ ...p, id: frc.length, fdc: net[frc.length][0] })
    }
    const a = reader({ sites, frc, s: 0.36 })
    const views = [['tissue', maskPoints(a)]]
    if (legacy) views.push(['radiusOnly', maskPoints(a, false)])
    for (const [view, obs] of views) {
      if (t % 10 === 0 && hist[view]) Object.assign(obs, hist[view])
      const details = obs.sample(labels)
      if (t % 10 === 0) hist[view] = { last: obs.last, tracks: obs.tracks, steps: obs.steps }
      const bridge = saddle(obs.points, details[2].large)
      for (const [j, r] of details.entries()) {
        const summary = { ...r.measures }
        if (t % 10 !== 0)
          for (const k of ['minutes', 'stable', 'joins', 'old30', 'fdc30', 'tracks120'])
            summary[k] = null
        series.push({
          id,
          t,
          view,
          cut: 65 + 5 * j,
          probes: obs.points.length,
          ...summary,
          saddle: bridge?.fraction ?? null,
          x: bridge?.x ?? null,
          y: bridge?.y ?? null,
          z: bridge?.z ?? null,
        })
      }
    }
  }
  write('study/cache/' + id + '.mask', JSON.stringify(series))
  console.log(
    id,
    series.filter((r) => r.t === 360 && r.view === 'tissue').map((r) => r.minutes),
    series.filter((r) => r.t === 340 && r.cut === 70).map((r) => r.count),
  )
}
if (process.argv[1]?.endsWith('mask-scan.js')) {
  mkdirSync('study/cache', { recursive: true })
  mkdirSync('study/results', { recursive: true })
  const out = []
  for (const id of readdirSync('study/raw').sort()) {
    const fn = 'study/cache/' + id + '.mask'
    if (!existsSync(fn) || process.argv.includes('--all')) scanMask(id)
    if (existsSync(fn)) out.push(...JSON.parse(read(fn, 'utf8')))
  }
  if (out.length)
    write('study/results/tissue-mask.csv', csv([Object.keys(out[0]), ...out.map(Object.values)]))
}
