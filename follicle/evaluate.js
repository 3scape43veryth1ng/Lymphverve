import { arms } from './arms.js'
import { graph, detect, rules, connect, alternate, summaries, directed, section } from './detector.js'
import { asCSV } from '../mouse/io.js'
import fs from 'node:fs'
import { gunzipSync } from 'node:zlib'
const dir = process.argv[2] || 'runs',
  partial = process.argv.includes('--partial')
const end = [],
  areas = [],
  profiles = [],
  series = [],
  slices = {}
const dest = 'follicle/examples/'
for (const arm of Object.keys(arms))
  for (let seed = 42; seed <= 46; seed++) {
    const path = dir + '/' + arm + '-' + seed + '.gz'
    if (!fs.existsSync(path) && partial) continue
    const { obs, history } = JSON.parse(gunzipSync(fs.readFileSync(path)))
    const last = { base: [], strict: [], loose: [] }
    const nulls = Array.from({ length: 99 }, () => [])
    for (const o of obs) {
      const key = { arm, seed, time: o.time }
      const cells = o.cells.map(([uid, t, x, y, z, reg, ...w]) => ({ uid, t, x, y, z, reg, w }))
      const g = graph(cells, o.scale)
      const m = history[o.time / 10],
        nB = g.labels.reduce((x, y) => x + y, 0)
      for (const [name, rule] of Object.entries(rules)) last[name] = connect(last[name], detect(g, rule))
      const found = last.base
      const row = {
        ...key,
        ...m,
        ...directed(m, nB, g.pts.length - nB),
        sep: m.sep,
        ...summaries(found),
        fdc: g.frc.filter((p) => p.f >= 0.5).length,
        frc: g.frc.length,
        loose: summaries(last.loose).persistent,
        strict: summaries(last.strict).persistent,
        vol: m.vol,
        count: m.count,
      }
      series.push(row)
      for (const { ids, ...rest } of found) areas.push({ ...key, ...rest })
      if (o.time >= 960)
        for (let k = 0; k < 99; k++) {
          nulls[k] = connect(
            nulls[k],
            detect(g, rules.base, alternate(g, Math.imul(k + 12345, 0x67ab3de1) ^ seed)),
          )
        }
      if (o.time === 1200) {
        const ns = nulls.map((x) => summaries(x).persistent)
        const stable = found.filter((x) => x.streak >= 3)
        const near = new Set(
          g.frc.filter((p) =>
            stable.some(
              (x) => (x.x - p.x) ** 2 + (x.y - p.y) ** 2 + (x.z - p.z) ** 2 <= (x.R + 20) ** 2,
            ),
          ),
        )
        const fnear = [...near].filter((p) => p.f >= 0.5).length
        end.push({
          ...row,
          nullMax: Math.max(...ns),
          nullMean: ns.reduce((x, y) => x + y, 0) / 99,
          p: (1 + ns.filter((n) => n >= row.persistent).length) / 100,
          nearFRC: near.size,
          nearFDC: fnear,
          farFDC: row.fdc - fnear,
          farFRC: row.frc - near.size,
        })
        for (const q of section(cells, o.scale)) profiles.push({ ...key, ...q })
      }
      if (seed === 42 && [0, 600, 1200].includes(o.time)) {
        slices[arm + o.time] = {
          objects: found.map(({ ids, ...r }) => r),
          cells: cells.map((p) => [
            p.t,
            ...[p.x, p.y, p.z].map((v) => Math.round(v * o.scale)),
            ...(p.t === 5 ? [Math.round(p.w[3] * 100)] : []),
          ]),
        }
      }
    }
    if (!partial) fs.writeFileSync(dir + '/' + arm + '-' + seed + '.csv', asCSV(history))
  }
for (const key of Object.keys(arms)) {
  const a = end.filter((r) => r.arm === key)
  if (!a.length) continue
  const mean = (k) => +(a.reduce((v, r) => v + r[k], 0) / a.length).toFixed(2)
  console.log(
    key,
    a.length,
    ...['b_pp', 't_pp', 'candidate', 'persistent', 'fdcNear', 'loose', 'strict', 'fdc', 'nullMax'].map(
      mean,
    ),
  )
}
if (!partial) {
  if (end.length !== 60) throw Error('Missing runs')
  for (const [name, rows] of Object.entries({ end, areas, profiles, series }))
    fs.writeFileSync(dest + name + '.csv', asCSV(rows))
  fs.writeFileSync(dest + 'snapshots.json', JSON.stringify(slices))
}
