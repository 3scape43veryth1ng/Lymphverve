import fs from 'node:fs'
import assert from 'node:assert/strict'
import { Worker, workerData, parentPort, isMainThread } from 'node:worker_threads'
import { Organ } from './engine.js'
import { csv } from '../atlas/data.js'
const names = {
  access: {},
  shuffle: { init: 'shuffle' },
  uniform: { init: 'uniform' },
  zeroPressure: { dp: 0 },
  noAbsorption: { absorb: 0 },
  frozen: { elastic: 0 },
  noAdhesion: { adh: 0 },
  moreEntry: { entry: 2, exit: 0 },
  fine: { interval: 1 },
  full: { length: 1000 },
}
const jobs = []
for (const seed of [301, 302, 303, 304, 305, 306]) {
  for (const arm of ['access', 'shuffle', 'uniform']) jobs.push({ arm, seed, duration: 600 })
}
for (const arm of Object.keys(names).slice(3)) jobs.push({ arm, seed: 301, duration: 600 })
if (!isMainThread) {
  const rows = []
  for (const job of workerData) {
    const { seed, arm, duration } = job
    const sim = new Organ({ seed, ...names[arm] })
    let peak = 0,
      over = 0
    while (sim.time < duration) {
      sim.step()
      peak = Math.max(peak, sim.fluid.balance)
      over = Math.max(over, sim.deep)
    }
    for (const v of sim.history) {
      assert.equal(v.N, sim.initial.N + v.entered - v.exited)
      assert.ok(Object.values(v).every(Number.isFinite))
    }
    assert(peak < 1e-5)
    const row = { arm, seed, ...sim.metrics(), peakBalance: peak, peakDeep: over }
    rows.push(row)
    console.log(arm, seed, row.N, row.volume.toFixed(5), row.within20_pp.toFixed(3))
  }
  parentPort.postMessage(rows)
} else {
  const runs = (
    await Promise.all(
      [0, 1, 2].map(
        (k) =>
          new Promise((resolve, reject) => {
            const w = new Worker(new URL(import.meta.url), {
              workerData: jobs.filter((_, j) => j % 3 === k),
            })
            w.on('message', resolve)
            w.on('error', reject)
          }),
      ),
    )
  )
    .flat()
    .sort((a, b) => a.seed - b.seed || a.arm.localeCompare(b.arm))
  assert.equal(runs.length, jobs.length)
  fs.writeFileSync('organ/results.csv', csv([Object.keys(runs[0]), ...runs.map(Object.values)]))
  const results = Object.keys(names).map((arm) => {
    const rr = runs.filter((a) => a.arm === arm)
    const mean = (k) => rr.reduce((s, r) => s + r[k], 0) / rr.length
    const row = { arm, n: rr.length }
    for (const k of [
      'within20_pp',
      'speed_um_min',
      'flow_um_s',
      'volume',
      'displacement_um',
      'entered',
      'exited',
      'nearHEV',
      'maxOverlap',
      'inflow',
      'outflow',
      'absorption',
    ])
      row[k] = mean(k)
    row.maxBalance = Math.max(...rr.map((r) => r.peakBalance))
    return row
  })
  fs.writeFileSync('organ/results.json', JSON.stringify(results, null, 2))
}
