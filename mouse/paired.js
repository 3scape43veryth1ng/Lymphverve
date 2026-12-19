import { paired, met, summary } from './experiment.js'
import { defaults } from './simulation.js'
import { asCSV, readInput, validate, parameters } from './io.js'
import fs from 'node:fs'
const arg = process.argv[2] || '{}'
const options = JSON.parse(arg.trim().startsWith('{') ? arg : fs.readFileSync(arg, 'utf8').trim())
const { config, initialCells = null, key = 'locality', value = 0, seconds = 300, count = 3 } = options
const { cfg, custom } = readInput(
  JSON.stringify({ version: 2, config: config || defaults, initialCells }),
)
if (
  !Object.hasOwn(parameters, key) ||
  !Number.isSafeInteger(seconds) ||
  seconds < 10 ||
  seconds % 10 ||
  !Number.isSafeInteger(count) ||
  count < 1
)
  throw Error('Check key, duration in multiples of 10 s, and number of repeats')
validate({ [key]: value })
if (custom) cfg.n = custom.length
let rows = []
for (const step of paired(cfg, custom, key, value, seconds, count)) rows = step.rows
const dir = process.argv[3] || '.'
fs.mkdirSync(dir, { recursive: true })
fs.writeFileSync(dir + '/paired.csv', asCSV(rows))
fs.writeFileSync(
  dir + '/paired.json',
  JSON.stringify({ config: cfg, key, value, seconds, count, initialCells }, null, 2),
)
for (const k of Object.keys(met)) {
  const { A, B, diff, sd } = summary(rows, k)
  console.log(k, { start: A[0], A: A.at(-1), B: B.at(-1), diff, sd })
}
