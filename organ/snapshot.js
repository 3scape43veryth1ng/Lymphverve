import fs from 'node:fs'
import { gzipSync } from 'node:zlib'
import { Organ } from './engine.js'
import { sample } from './observer.js'
import { freeze } from './frame.js'
const sim = new Organ({ seed: 301, init: 'access' })
const snapshots = []
let a
for (;;) {
  if (sim.time % 600 === 0) {
    a = sample(sim, a)
    if (sim.time % 10800 === 0) {
      const f = freeze(sim)
      f.fields = f.fields.map((k) => Array.from(k))
      f.assay = a.measures
      f.history = sim.history.slice()
      snapshots.push(JSON.stringify(f))
      fs.writeFileSync('organ/record.b64', gzipSync('[' + snapshots.join(',') + ']').toString('base64'))
      console.log(sim.time, f.stat.N, a.measures[1].minutes)
    }
  }
  if (sim.time === 21600) break
  sim.step()
}
