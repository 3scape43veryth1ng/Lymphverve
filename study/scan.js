// Post-processing only. Always track on a ten-minute grid for the primary outcome.
import { components } from '../boundary/assay.js'
import { d2 } from '../naive/tissue.js'
import { grid8 as grid } from '../organ/anatomy.js'
import {
  readFileSync as read,
  writeFileSync as write,
  mkdirSync,
  readdirSync,
  existsSync,
} from 'node:fs'
import { gzipSync, gunzipSync } from 'node:zlib'
import { reader } from './probes.js'
import assert from 'node:assert/strict'

export function saddle(points, groups) {
  // Maximum of minimum fractions among all paths between the two largest
  // 75% components. Adding sites in decreasing order gives the exact answer.
  if (groups.length < 2) return null
  const root = new Int32Array(points.length).fill(-1),
    target = groups.slice(0, 2).map((v) => v.ids[0])
  const find = (i) => {
    while (i !== root[i]) i = root[i]
    return i
  }
  for (const p of points
    .filter((p) => p.fraction > 0)
    .sort((a, b) => b.fraction - a.fraction || a.id - b.id)) {
    root[p.id] = p.id
    for (const j of p.links) {
      if (root[j] < 0) continue
      const i = find(j)
      if (i !== p.id) root[i] = p.id
    }
    if (target.every((i) => root[i] >= 0) && find(target[0]) === find(target[1])) return p
  }
  return null
}
const xyz = (p) => [p.x, p.y, p.z]
const mean = (xs) => (xs.length ? xs.reduce((a, b) => a + b, 0) / xs.length : null)
function scan(data, history) {
  const { rows, grid: g, net, t } = data,
    s = 0.36,
    sites = [],
    frc = [],
    labels = []
  for (const [v, x, y, z, uid, rad, i] of rows) {
    const p = { id: sites.length, x: x * s, y: y * s, z: z * s, uid, i }
    if (v < 2) {
      sites.push(p)
      labels.push(v)
    }
    if (v === 4) {
      p.id = frc.length
      p.fdc = net[p.id][0]
      frc.push(p)
    }
  }
  const ob = reader({ sites, frc, s })
  if (history) {
    ob.last = history.last
    ob.steps = history.steps
    ob.tracks = history.tracks
  }
  const out = ob.sample(labels),
    points = ob.points
  const info = out.map((v) => v.measures)
  if (history) Object.assign(history, { last: ob.last, steps: ob.steps, tracks: ob.tracks })
  const large = out[2].large
  const p = saddle(points, large)
  for (const a of points) {
    let b = 0
    for (const k of a.group) b += labels[k]
    a.b = b
    a.t = a.group.length - b
  }
  const chem = new Map(g.map((row) => [row[0], row.slice(1)]))
  const get = (p) => {
    if (!p) return {}
    const c = chem.get(grid.at(p.x / s, p.y / s, p.z / s))
    const local = frc.filter((a) => d2(p, a) <= 1024)
    return {
      at: xyz(p),
      b: p.b,
      t: p.t,
      frac: p.fraction,
      frc: local.length,
      fdc: local.filter((a) => a.fdc >= 0.5).length,
      cx: c[0],
      c19: c[1],
      c21: c[2],
      bound: c[4],
      flow: c[5],
      tension: mean(local.map((a) => net[a.id][4])),
    }
  }
  const cores = large
    .slice(0, 2)
    .sort((a, b) => a.y - b.y)
    .map((q) => {
      const items = points.filter((a) => q.ids.includes(a.id))
      const near = items.slice().sort((a, b) => d2(q, a) - d2(q, b))[0]
      const bIDs = sites.filter((a) => labels[a.id] === 1 && d2(a, q) <= 32 ** 2).map((a) => a.uid)
      return { n: q.n, center: xyz(q), ...get(near), ids: bIDs }
    })
  const pos = points.map((p) => [p.b, p.t])
  const state = {
    t,
    info,
    cores,
    bridge: get(p),
    face70: components(points, 0.7, true).large.length,
    regs: out.map((v) =>
      v.regions.map((q) => [
        q.x,
        q.y,
        q.z,
        q.R,
        q.fdc,
        q.inFraction,
        q.rimFraction,
        q.track,
        q.probes,
      ]),
    ),
    fdc: frc.filter((a) => a.fdc >= 0.5).length,
    fdcSum: frc.reduce((k, a) => k + a.fdc, 0),
    lt: mean(net.map((a) => a[2])),
    tnf: mean(net.map((a) => a[3])),
    yap: mean(net.map((a) => a[9])),
    cx: mean(g.map((a) => a[1])),
    c19: mean(g.map((a) => a[2])),
    c21: mean(g.map((a) => a[3])),
    bound: mean(g.map((a) => a[5])),
    ...data.m,
  }
  if (!history)
    for (const q of info)
      for (const key of ['minutes', 'stable', 'joins', 'old30', 'fdc30', 'tracks120']) delete q[key]
  return { state, pos, points }
}
export function processRun(id, partial = false) {
  const dir = 'study/raw/' + id + '/',
    dest = 'study/cache/' + id
  const meta = JSON.parse(read(dir + 'meta.json', 'utf8'))
  if (!partial && !existsSync(dir + meta.duration + '.json.gz')) return
  const files = readdirSync(dir)
    .filter((v) => v.endsWith('.json.gz'))
    .map((v) => Number(v.split('.')[0]))
    .sort((a, b) => a - b)
  const hist = { last: [], steps: 0, tracks: 0 },
    map = [],
    series = []
  let points
  for (const t of files) {
    const frame = JSON.parse(gunzipSync(read(dir + t + '.json.gz')))
    const result = scan(frame, t % 10 === 0 ? hist : null)
    if (!points) points = result.points.map(xyz)
    series.push(result.state)
    map.push(result.pos)
    assert.ok(frame.m.fluxError < 1e-6)
  }
  mkdirSync('study/cache', { recursive: true })
  write(dest + '.json', JSON.stringify({ meta, series }))
  write(dest + '.json.gz', gzipSync(JSON.stringify({ points, map })))
  if (!partial) {
    const times = new Set(series.map((x) => x.t))
    for (let t = 0; t <= meta.duration; t += 10) assert(times.has(t))
    if (meta.duration === 420) for (let t = 320; t <= 360; t++) assert(times.has(t))
    write(dest + '.done', '')
  }
  const end = series.find((z) => z.t === 360) ?? series.at(-1)
  console.log(
    id,
    series.length,
    end.t,
    end.info.map((q) => q.minutes),
    end.bridge.frac,
  )
}
if (process.argv[1]?.endsWith('/scan.js')) {
  const selected = process.argv.slice(2).filter((v) => !v.startsWith('--'))
  for (const id of selected.length ? selected : readdirSync('study/raw').sort()) {
    if (process.argv.includes('--new') && existsSync('study/cache/' + id + '.done')) continue
    processRun(id, process.argv.includes('--partial'))
  }
}
