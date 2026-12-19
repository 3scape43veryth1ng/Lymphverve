// Short paired experiments. A shared seed bank and equal durations separate the
// changes in geometry conditioning, evidence, secretion, and stimulation.
import fs from 'node:fs'
import { model } from './engine.js'
import { population, condition } from './spatial.js'
const spatial = population(fs.readFileSync('atlas/examples/visium_pbs.csv', 'utf8'))
const base = { bankF: 301, bankP: 301, motionSeed: 301 }
const configs = {
  reference: {},
  explore: { evidence: 'explore' },
  twin: { mode: 'twin' },
  twinExplore: { mode: 'twin', evidence: 'explore' },
  noIFNG: { release: { IFNG: 0 } },
  lowVEGFA: { release: { VEGFA: 0.5 } },
  lowCCR7: { sensitivity: { Ccr7: 0.65 } },
  noPressure: { dp: 0 },
  challenge: { evidence: 'explore', antigen: 1, polarization: { IL4: 0.5, IL13: 0.5, IL17A: 0.5 } },
  shortInterval: { period: 2 },
}
const rows = [],
  end = +(process.argv[2] ?? 600)
for (const [scenario, cfg] of Object.entries(configs)) {
  const sim = model({ ...base, ...cfg }, {}, {}, {}, cfg.mode ? condition(spatial) : null)
  while (sim.time < end) sim.step()
  const m = sim.metrics()
  const max = (t) => Math.max(...sim.cells.filter((a) => a.t === t).map((a) => a.state.activation))
  rows.push({
    scenario,
    config: cfg,
    time: sim.time,
    LEC_Prox1: m.LEC_Prox1,
    LEC_STAT1: m.LEC_STAT1,
    LEC_diameter: m.LEC_diameter,
    relative_conductance: m.relative_conductance,
    volume: m.volume,
    flow_um_s: m.flow_um_s,
    outflow: m.outflow,
    absorbed: m.absorption,
    fluxError: m.fluxError,
    segregation: m.within20_pp,
    speed: m.speed_um_min,
    IFNG: m.mean_IFNG,
    VEGFA: m.mean_VEGFA,
    CXCL13: m.mean_CXCL13,
    T_max: max(0),
    B_max: max(1),
  })
  console.log(scenario, m.relative_conductance, m.LEC_Prox1, max(0), max(1))
}
fs.mkdirSync('v10/results', { recursive: true })
fs.writeFileSync('v10/results/conditions.json', JSON.stringify(rows, null, 2) + '\n')
