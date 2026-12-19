// Isolated virtual cell tests. The observation sign comes from the rule set.
// This checks implementation, not an independent biological validation.
import { mkdirSync, writeFileSync } from 'node:fs'
import { SignalRegistry } from './registry.js'
import { makeState, sense } from './program.js'
import { CoupledFluid } from './transport.js'
import { grid8 as g } from '../organ/anatomy.js'
import { parameters } from '../organ/engine.js'
import assert from 'node:assert/strict'
function assay(exposure, knockdown = {}, relay = false) {
  const cfg = { ...parameters, evidence: 'explore', block: knockdown }
  const reg = new SignalRegistry({}, cfg)
  const f = new CoupledFluid(cfg, reg)
  const i = g.active[0]
  for (const [key, v] of Object.entries(exposure)) f.map.get(key).c[i] = v
  const lec = { t: 5, i, fx: 0, fy: 0, fz: 0 }
  const s = makeState(lec, reg, {}, cfg)
  let mediator = 0
  // In the corneal comparator only, a distinct epithelial compartment
  // couples exposure to VEGF-C secretion. The LN has no corneal epithelium.
  const epitope = reg.excluded.find((r) => r.to.includes('Epithelium'))
  for (let n = 0; n < 24 * 3600; n += 20) {
    if (relay) {
      const il = exposure.IL17A ?? 0
      mediator +=
        ((epitope.effects.Vegfc * il) / (epitope.kd + il) - mediator) * -Math.expm1(-20 / 540)
      f.map.get('VEGFC').c[i] = mediator
      f.map.get('IL17A').c[i] = 0
    }
    sense(lec, 20, cfg)
  }
  return {
    exposure,
    knockdown,
    relay,
    prox1: s.protein.Prox1,
    lyve1: s.protein.Lyve1,
    diameter: s.diameter,
    density: s.density,
    permeability: s.permeability,
    conductance: s.diameter ** 2 * s.density * s.permeability,
  }
}
const output = {
  control: assay({}),
  VEGF: assay({ VEGFC: 0.08 }),
  IFNg: assay({ IFNG: 0.08 }),
  JAK1blocked: assay({ IFNG: 0.08 }, { JAK1: 1 }),
  Th2: assay({ IL4: 0.08, IL13: 0.08 }),
  Th2single: assay({ IL4: 0.08 }),
  IL17direct: assay({ IL17A: 0.08 }),
  TRAF6blocked: assay({ IL17A: 0.08 }, { TRAF6: 1 }),
  IL17epithelial: assay({ IL17A: 0.08 }, {}, true),
}
for (const k of ['IFNg', 'Th2', 'IL17direct']) assert(output[k].prox1 < output.control.prox1)
for (const k of ['JAK1blocked', 'TRAF6blocked']) assert.equal(output[k].prox1, output.control.prox1)
for (const k of ['VEGF', 'IL17epithelial']) assert(output[k].density > output.control.density)
assert(output.Th2.prox1 < output.Th2single.prox1)
mkdirSync('v10/results', { recursive: true })
writeFileSync('v10/results/assays.json', JSON.stringify(output, null, 2) + '\n')
console.table(
  Object.fromEntries(Object.entries(output).map(([k, v]) => [k, [v.prox1, v.conductance]])),
)
