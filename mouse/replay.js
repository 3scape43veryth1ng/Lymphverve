// Replay timed parameter changes from an exported run.
import fs from 'node:fs'
import { Simulation } from './simulation.js'
import { snapshot, readInput, asCSV, validate, parameters } from './io.js'
const [file, out = '.'] = process.argv.slice(2)
const text = fs.readFileSync(file, 'utf8').trim()
fs.mkdirSync(out, { recursive: true })
const { time, events, initialConfig } = JSON.parse(text)
const { custom } = readInput(text)
if (!Number.isInteger(time) || time < 0 || time % 2 || !Array.isArray(events))
  throw Error('Invalid run duration or change log')
const sim = new Simulation(validate(initialConfig), custom)
let j = 0
for (;;) {
  while (j < events.length && events[j][0] === sim.time) {
    const [, key, value] = events[j++]
    if (!Object.hasOwn(parameters, key)) throw Error('Unknown parameter')
    sim.set(key, validate({ [key]: value })[key])
  }
  if (sim.time === time) break
  sim.step()
}
if (j !== events.length) throw Error('Change timestamps are out of order')
fs.writeFileSync(out + '/replay-cells.csv', snapshot(sim))
fs.writeFileSync(out + '/replay-history.csv', asCSV(sim.history))
