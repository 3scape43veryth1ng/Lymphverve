// Paired counterfactuals in the full agent model. Compare with the first two hours of F=P=M=301.
import { mkdirSync, writeFileSync } from 'node:fs'
import { join } from 'node:path'
import { model } from '../v10/engine.js'
import { checkLedger } from './screen.js'
import { credit } from '../v10/credit.js'

const base = { seed: 301, bankF: 301, bankP: 301, motionSeed: 301 }
const configs = {
  noHoming: { homeostasis: true, pnad: 0 },
  noS1PR1: { homeostasis: true, sensitivity: { S1pr1: 0 } },
  legacyNoMultiplier: {},
}
const dir = process.argv[2] ?? 'v11/results'
mkdirSync(dir, { recursive: true })
const archive = { credit, base, experiments: [] }
for (const [name, cfg] of Object.entries(configs)) {
  const sim = model({ ...base, ...cfg })
  // Remove only the direct lymphatic conductance multiplier. Hydraulic coupling stays on.
  if (name === 'legacyNoMultiplier') sim.coupling.egress = (a) => 0.7 + 0.6 * (a.state.Egress || 0)
  const records = [sim.metrics()]
  while (sim.time < 7200) {
    sim.step()
    if (sim.time % 600 === 0) {
      const r = sim.metrics()
      if (!Object.values(r).every(Number.isFinite) || r.fluxError > 1e-6)
        throw Error('Invalid simulation')
      checkLedger(r, records[0])
      if ((name === 'noHoming' && r.entered) || (name === 'noS1PR1' && r.exited))
        throw Error('Intervention failed')
      records.push(r)
    }
  }
  archive.experiments.push({ name, cfg, records })
  const r = records.at(-1)
  console.log(name, r.N, r.entered, r.exited, r.volume)
  writeFileSync(join(dir, 'interventions.json'), JSON.stringify(archive, null, 2))
}
