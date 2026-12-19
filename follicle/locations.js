// Post hoc location audit. Coordinates are never fed back into the model.
import fs from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { radius2 } from '../mouse/flow.js'
import { asCSV } from './io.js'
const root = process.argv[2] || 'runs'
const [header, ...lines] = fs.readFileSync('follicle/examples/areas.csv', 'utf8').trim().split(/\r?\n/),
  fields = header.split(',')
const records = []
let key = '',
  scale,
  ranks
for (const line of lines) {
  const d = Object.fromEntries(line.split(',').map((v, i) => [fields[i], i === 0 ? v : +v]))
  if (d.time !== 1200 || d.streak < 3) continue
  const label = d.arm + '-' + d.seed
  if (key !== label) {
    key = label
    const shot = JSON.parse(gunzipSync(fs.readFileSync(root + '/' + label + '.gz'))).obs.at(-1)
    scale = shot.scale
    ranks = shot.cells.filter((v) => v[1] === 1).map((v) => Math.sqrt(radius2(...v.slice(2, 5))))
  }
  const [x0, y0, z0] = [d.x, d.y, d.z].map((v) => v / scale)
  const radial = Math.sqrt(radius2(x0, y0, z0))
  const b_percentile = (100 * ranks.filter((v) => v <= radial).length) / ranks.length
  records.push({ ...d, x0, y0, z0, radial, b_percentile })
}
fs.writeFileSync('follicle/examples/centers.csv', asCSV(records))
