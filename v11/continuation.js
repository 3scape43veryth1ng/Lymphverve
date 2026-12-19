// Analyze an independently driven, longer trajectory without adding it to the six-hour cohort.
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs'
import { join } from 'node:path'
import { gunzipSync } from 'node:zlib'
import { checkLedger, intervalBudget, screen } from './screen.js'
import { zones } from './zones.js'
import { csv } from '../atlas/data.js'
import { credit } from '../v10/credit.js'

const [longDir = 'private/long', mainDir = 'v11/runs', out = 'v11/results'] = process.argv.slice(2)
const load = (dir) =>
  JSON.parse(gunzipSync(readFileSync(join(dir, 'emergence-baseline-301-301-301.json.gz'))))
const longer = load(longDir),
  main = load(mainDir)
const { records, cfg, samples } = longer
const { trafficSeed, ...base } = cfg
if (!base.homeostasis || trafficSeed !== 302 || JSON.stringify(main.cfg) !== JSON.stringify(base))
  throw Error('Continuation must differ only in traffic seed')
for (const k of ['positions', 'graph', 'motion'])
  if (main.hashes[k] !== longer.hashes[k]) throw Error('Initial conditions changed')
if (records.length !== 109 || samples.length !== 19) throw Error('Incomplete 18-hour trajectory')
for (const [i, r] of records.entries()) {
  if (
    r.time_s !== 600 * i ||
    r.volume <= 0 ||
    r.fluxError > 1e-6 ||
    !Object.values(r).every(Number.isFinite)
  )
    throw Error('Bad trajectory')
  checkLedger(r, records[0])
}
const rows = samples.map((sample, i) => {
  const r = records[i * 6]
  if (sample.time !== r.time_s) throw Error('Missing hourly positions')
  return { hour: i, ...zones(sample, r, records[0]) }
})
const first = records[0],
  last = records.at(-1)
const summary = {
  credit,
  cfg,
  first6h: screen(records.slice(0, 37)),
  intervals: [0, 36, 72].flatMap((i) =>
    ['T', 'B'].map((t) => intervalBudget(records[i], records[i + 36], t)),
  ),
  endHours: [6, 12, 18].map((hour) => {
    const r = records[hour * 6],
      before = records[hour * 6 - 12]
    return {
      hour,
      N: r.N,
      T: r.T,
      B: r.B,
      volume: r.volume,
      netPerHour: (r.N - before.N) / (2 * first.N),
      pairMinutes: r.tissue70_minutes,
      wholeMinutes: r.all70_minutes,
    }
  }),
  nadir: Math.min(...records.map((r) => r.N)),
  minVolume: Math.min(...records.map((r) => r.volume)),
  maxVolume: Math.max(...records.map((r) => r.volume)),
  peakMinutes: Math.max(...records.map((r) => r.tissue70_minutes)),
  finalCountChange: last.N / first.N - 1,
}
mkdirSync(out, { recursive: true })
for (const [name, data] of [
  ['long', records],
  ['long-zoning', rows],
  ['long-intervals', summary.intervals],
])
  writeFileSync(join(out, name + '.csv'), csv([Object.keys(data[0]), ...data.map(Object.values)]))
writeFileSync(join(out, 'continuation.json'), JSON.stringify(summary, null, 2))
console.table(summary.endHours)
