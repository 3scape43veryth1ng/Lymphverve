// Descriptive overlap of B-rich material probes, independent of the pair tracking rule.
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs'
import { join } from 'node:path'
import { gunzipSync } from 'node:zlib'
import { replay } from './replay.js'
import { csv } from '../atlas/data.js'
import protocol from './protocol.json' with { type: 'json' }

const [src = 'v12/runs', out = 'v12/results'] = process.argv.slice(2)
const rows = []
for (const F of protocol.F) {
  const lookup = {}
  for (const arm of ['rest', 'mixed', 'pulse']) {
    const r = JSON.parse(gunzipSync(readFileSync(join(src, [arm, F, 0].join('-') + '.json.gz'))))
    if (r.cfg.F !== F || r.arm !== arm) throw Error('Unexpected arm')
    const map = new Map()
    replay(r, map)
    lookup[arm] = map
  }
  for (const [h, ref] of lookup.rest) {
    for (const other of ['initial', 'mixed', 'pulse']) {
      const b = other === 'initial' ? lookup.rest.get(0) : lookup[other].get(h)
      const common = [...ref].filter((i) => b.has(i)).length
      const union = ref.size + b.size - common
      rows.push({
        F,
        h,
        other,
        rest: ref.size,
        reference: b.size,
        common,
        union,
        jaccard: union ? common / union : null,
      })
    }
  }
}
mkdirSync(out, { recursive: true })
writeFileSync(
  join(out, 'locations.csv'),
  csv([Object.keys(rows[0]), ...rows.map((a) => Object.values(a))]),
)
