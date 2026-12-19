import fs from 'node:fs'
import { Organ } from './engine.js'
import { sample } from './observer.js'
import { csv } from '../atlas/data.js'
const init = process.argv[2] || 'access',
  seed = +(process.argv[3] || 301),
  duration = +(process.argv[4] || 21600)
if (!Number.isInteger(duration) || duration < 0 || duration > 72000 || duration % 600 !== 0)
  throw Error('Use whole ten-minute windows.')
import { freeze } from './frame.js'
import { gzipSync } from 'node:zlib'
const guard = process.argv[5] !== 'baseline'
const snapshots = []
const sim = new Organ({ init, seed, guard })
const rows = []
let a
for (;;) {
  a = sample(sim, a)
  for (const [i, m] of a.measures.entries())
    rows.push({
      init,
      seed,
      cut: 65 + 5 * i,
      ...sim.metrics(),
      FDC: sim.nodes.filter((x) => x.fdc >= 0.5).length,
      ...m,
    })
  fs.writeFileSync(
    (guard ? 'organ/long-' : 'organ/unconstrained/long-') + init + '-' + seed + '.csv',
    csv([Object.keys(rows[0]), ...rows.map(Object.values)]),
  )
  if (guard && seed === 301 && init === 'access' && duration === 21600 && sim.time % 10800 === 0) {
    const f = freeze(sim)
    f.fields = f.fields.map((k) => Array.from(k))
    f.assay = a.measures
    f.history = sim.history.slice()
    snapshots.push(JSON.stringify(f))
    if (snapshots.length === 3)
      fs.writeFileSync('organ/record.b64', gzipSync('[' + snapshots.join(',') + ']').toString('base64'))
  }
  console.log(init, sim.time, a.measures[1].count, sim.cells.length, sim.worst, sim.rejected)
  if (sim.time >= duration) break
  for (let i = 0; i < 600 / sim.dt; i++) sim.step()
}
