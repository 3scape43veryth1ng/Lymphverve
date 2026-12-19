import fs from 'node:fs'
import { Model } from './model.js'
import { Experiment } from './observer.js'
const [file, out = 'replay5'] = process.argv.slice(2)
const input = JSON.parse(fs.readFileSync(file, 'utf8'))
if (
  input.version !== 5 ||
  !input.config ||
  !Number.isInteger(input.time) ||
  input.time < 0 ||
  input.time > 600
)
  throw Error('Invalid version or minute')
const s = new Model(input.config),
  exp = new Experiment(s)
for (let n = 0; n < input.time; n++) exp.step()
fs.mkdirSync(out, { recursive: true })
fs.writeFileSync(
  out + '/history.json',
  JSON.stringify({
    summary: s.summary,
    history: s.history,
    current: s.metrics(),
    centers: exp.centers,
    pairs: [...s.closed, ...s.pairs.map((p) => s.record(p))],
  }),
)
console.log(s.metrics())
