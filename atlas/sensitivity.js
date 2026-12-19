// An observer-only check of fixed vs. baseline-odds-adjusted detection.
// The stroma, geometry and motion solver see no bin assignments or analysis thresholds.
import fs from 'node:fs'
import { Worker, isMainThread, parentPort, workerData } from 'node:worker_threads'
import { model, adjustedComponents } from './live.js'
import { Assay, cuts } from '../boundary/assay.js'
import { frame } from '../boundary/replay.js'
import { defaults } from './integrate.js'
import { csv, parseText } from './data.js'
import audit from './audit.json' with { type: 'json' }
import assert from 'node:assert/strict'
if (isMainThread) {
  const seeds = Array.from({ length: 12 }, (_, i) => 301 + i)
  const count = 3
  const runs = await Promise.all(
    Array.from(
      { length: count },
      (_, k) =>
        new Promise((resolve, reject) => {
          const worker = new Worker(new URL(import.meta.url), {
            workerData: seeds.filter((_, i) => i % count === k),
          })
          worker.on('message', resolve)
          worker.on('error', reject)
          worker.on('exit', (code) => {
            if (code) reject(new Error('worker exit ' + code))
          })
        }),
    ),
  )
  const obs = runs.flat().sort((a, b) => a.seed - b.seed || a.blend - b.blend || a.cut - b.cut)
  const { rows, header } = parseText(fs.readFileSync('boundary/results/end.csv', 'utf8'))
  const v6 = rows.map((r) => Object.fromEntries(header.map((k, i) => [k, r[i]])))
  for (const a of obs.filter((x) => x.blend === 0)) {
    const m = v6.find(
      (r) =>
        r.arm === 'strong' &&
        +r.cut === Math.round(100 * a.cut) &&
        +r.seed === a.seed &&
        +r.minute === 600,
    )
    for (const k of ['share', 'area', 'giant', 'stable', 'count'])
      assert.ok(Math.abs(a[k] - Number(m[k])) < 1e-7)
  }
  const summary = []
  for (const cut of cuts)
    for (const blend of [0, 0.5]) {
      const all = obs.filter((v) => v.cut === cut && v.blend === blend)
      const sum = (k) => all.reduce((s, v) => s + v[k], 0)
      const n = all.length
      assert.equal(n, 12)
      summary.push({
        cut,
        blend,
        n,
        stable: sum('stable'),
        giant: sum('giant'),
        share: sum('share') / n,
        adjustedCut: all[0].adjustedCut,
        adjustedGiant: sum('adjustedGiant'),
        adjustedShare: sum('adjustedShare') / n,
      })
    }
  for (const [name, rows] of [
    ['seeds', obs],
    ['summary', summary],
  ])
    fs.writeFileSync('atlas/' + name + '.csv', csv([Object.keys(rows[0]), ...rows.map(Object.values)]))
  console.table(summary)
} else {
  const results = []
  for (const seed of workerData) {
    for (const blend of [0, 0.5]) {
      const parameters = blend ? audit.config.parameters : undefined
      const s = model('strong', seed, parameters),
        an = new Assay(s)
      let f
      for (let t = 0; t <= 600; t++) {
        if (t) s.step()
        if (t % 10 === 0) f = frame(s, an)
      }
      const bShare = parameters?.bShare ?? defaults.bShare
      for (const [j, cut] of cuts.entries()) {
        const adjusted = adjustedComponents(an.points, cut, bShare)
        results.push({
          seed,
          blend,
          cut,
          minute: 600,
          bShare,
          B0: s.summary.b0,
          T0: s.summary.t0,
          ...f.stats[j],
          ...adjusted,
        })
      }
      console.log(seed, blend)
    }
  }
  parentPort.postMessage(results)
}
