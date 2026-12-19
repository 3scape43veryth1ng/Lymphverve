// Exploratory analysis. Same absolute probe count in each 3D assay.
import { gunzipSync } from 'node:zlib'
import fs from 'node:fs'
import { Observer } from '../naive/observer.js'
import { components } from './assay.js'
import plan from './protocol.json' with { type: 'json' }
import { volumeScale } from '../naive/tissue.js'
const dir = process.argv[2],
  result = ['arm,seed,minute,top,cutoff,tied,largest,share,components,giant']
let obs
for (const arm of plan.primary)
  for (const seed of plan.validation) {
    const d = JSON.parse(gunzipSync(fs.readFileSync(dir + '/' + arm + '-' + seed + '.gz')))
    const sites = d.sites.map(([x, y, z], id) => ({ x, y, z, id }))
    if (!obs) obs = new Observer({ s: volumeScale, sites })
    if (JSON.stringify(obs.sim.sites) !== JSON.stringify(sites)) throw Error('Geometry mismatch')
    for (const t of [60, 120]) {
      if (!d.frames[t]) continue
      const b = Buffer.from(d.frames[t].uid, 'base64')
      obs.labels.set(
        Int8Array.from(new Int32Array(b.buffer, b.byteOffset, sites.length), (u) =>
          u < 0 ? -1 : u % 2,
        ),
      )
      obs.samples()
      const ranked = [...obs.points].sort((a, b) => b.fraction - a.fraction || a.id - b.id)
      const orig = ranked.map((p) => p.fraction)
      for (const n of [120, 240, 360]) {
        const cutoff = orig[n - 1]
        if (!cutoff) throw Error('Too few probes')
        ranked.forEach((p, i) => (p.fraction = +(i < n)))
        const v = components(obs.points, 0.5)
        const biggest = Math.max(...v.groups.map((g) => g.n))
        result.push(
          [
            arm,
            seed,
            10 * t,
            n,
            cutoff,
            orig.filter((x) => x === cutoff).length,
            biggest,
            biggest / n,
            v.large.length,
            +(biggest / n >= 0.8),
          ].join(','),
        )
      }
    }
  }
fs.writeFileSync(new URL('results/equal.csv', import.meta.url), result.join('\n') + '\n')
