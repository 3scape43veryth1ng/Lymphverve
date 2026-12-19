import { paired, met, summary } from '../src/experiment.js'
import { defaults } from '../src/simulation.js'
import { asCSV } from '../src/io.js'
import fs from 'node:fs'
const options = JSON.parse(process.argv[2] || '{}')
const { config, initialCells = null, key = 'taxis', value = 0, seconds = 300, count = 3 } = options
const cfg = { ...defaults, mix: true, ...config }
let rows = []
for (const step of paired(cfg, initialCells, key, value, seconds, count)) rows = step.rows
const dir = process.argv[3] || '.'
fs.writeFileSync(dir + '/paired.csv', asCSV(rows))
fs.writeFileSync(
  dir + '/paired.json',
  JSON.stringify({ config: cfg, key, value, seconds, count, initialCells }, null, 2),
)
for (const k of Object.keys(met)) {
  const { A, B, diff, sd } = summary(rows, k)
  console.log(k, { start: A[0], A: A.at(-1), B: B.at(-1), diff, sd })
}
