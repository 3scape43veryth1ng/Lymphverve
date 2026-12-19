import { Simulation, defaults } from './simulation.js'
import { stratified } from './checks.js'
import { measure } from './stats.js'
import { asCSV } from './io.js'
import { writeFileSync as write } from 'node:fs'
const count = 5,
  seconds = 600
const experiments = ['locality', 'taxis', 'elastic', 'clec', 'dp', 'feedback', 'entry']
const checks = [],
  runs = {},
  intervals = [],
  conditional = []
for (const key of ['baseline', ...experiments]) {
  let results = []
  for (let j = 0; j < count; j++) {
    const seed = 42 + j,
      cfg = { ...defaults, seed }
    if (key !== 'baseline') cfg[key] = 0
    const sim = new Simulation(cfg)
    function audit() {
      const result = stratified(sim.cells, sim.scale, seed + 12481)
      const info = { key, seed, time: sim.time }
      conditional.push({ ...info, ...result.local })
      for (const it of result.intervals) intervals.push({ ...info, ...it })
      for (const r of [30, 45, 75]) {
        const m = measure(sim.cells, sim.scale, r, 199, seed + 134)
        checks.push({ key, seed, time: sim.time, radius: r, ...m })
      }
    }
    if (key === 'baseline') audit()
    while (sim.time < seconds) sim.step()
    audit()
    results.push({ seed, history: sim.history })
  }
  runs[key] = results
  console.log(
    key,
    results.map((r) => r.history.at(-1).sep.toFixed(3)),
  )
  if (key !== 'baseline') {
    const rows = []
    for (let j = 0; j < count; j++)
      for (const arm of ['A', 'B']) {
        const { seed, history } = runs[arm === 'A' ? 'baseline' : key][j]
        for (const row of history)
          rows.push({ seed, arm, key, value: arm === 'A' ? defaults[key] : 0, ...row })
      }
    write('mouse/examples/' + key + '.csv', asCSV(rows))
  }
}
write('mouse/examples/null.csv', asCSV(checks))

write('mouse/examples/intervals.csv', asCSV(intervals))
write('mouse/examples/conditional.csv', asCSV(conditional))
