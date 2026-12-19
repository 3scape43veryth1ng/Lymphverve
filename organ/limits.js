// Small analytical controls. No biological outcomes are used to calibrate these checks.
import { parameters } from './engine.js'
import { grid8, M, H } from './anatomy.js'
import { Fluid, diffusivity } from './fluid.js'
import { mobility } from './mobility.js'
import proteins from './mouse-af.json' with { type: 'json' }
import { flow, transport } from '../mouse/flow.js'
import { csv } from '../atlas/data.js'
import assert from 'node:assert/strict'
import fs from 'node:fs'
const controls = []
function compare(law, expected, observed, tolerance, unit) {
  const difference = Math.abs(expected - observed)
  controls.push({ law, expected, observed, unit, difference, absolute_tolerance: tolerance })
  assert(difference <= tolerance, law + ' mismatch')
}
const zero = () => new Float64Array(M)
const h = 0.36 * H,
  grid = grid8
const f = flow(grid, 8, 15, 1, null, { spacing: h })
const flux = f.influx
compare('inflow = outflow + absorption', flux, f.outflux + f.absorbed, 1e-4, 'um3/s')
f.scale(7.5, 1)
compare('pressure halved', flux / 2, f.influx, 1e-8, 'um3/s')
f.scale(15, 2)
compare('viscosity doubled', flux / 2, f.influx, 1e-8, 'um3/s')
f.scale(0, 1)
compare('stationary without pressure drop', 0, f.max, 1e-10, 'um/s')
const c = zero(),
  dc = zero(),
  D = 10
const i = grid.at(-64, 0, 0)
c[i] = 1
transport(grid, f, c, dc, D, 0.2, h)
let m = 0,
  v = 0
for (const j of grid.active) {
  m += c[j]
  v += c[j] * grid.pos[j].reduce((sum, d, k) => sum + ((d - grid.pos[i][k]) * 0.36) ** 2, 0)
}
compare('zero-flow interior diffusion mass', 1, m, 1e-10, 'fraction')
compare('one-step diffusion second moment', 6 * D * 0.2, v, 1e-8, 'um2')
const n = 40000,
  dt = 1.5
const tracer = new Fluid(parameters)
const vel = [1.2, -0.6, 0.2]
tracer.hyd = { v: vel.map((u) => zero().fill(u)), net: zero() }
tracer.traces = Array.from({ length: n }, (_, j) => ({ p: [-64, 0, 0], idx: j % 4 }))
tracer.tracerStep(dt, 0.36)
for (let kind = 0; kind < 4; kind++) {
  const sigma = Math.sqrt((2 * diffusivity[kind] * dt) / parameters.mu),
    size = n / 4
  const sum = [0, 0, 0]
  let msd = 0
  for (let j = kind; j < n; j += 4) {
    const p = tracer.traces[j].p
    for (let k = 0; k < 3; k++) {
      const d = (p[k] + (k === 0 ? 64 : 0)) * 0.36
      sum[k] += d / size
      msd += (d - dt * vel[k]) ** 2 / size
    }
  }
  const title = ['CXCL13', 'CCL19', 'CCL21', 'IL7'][kind]
  for (let k = 0; k < 3; k++)
    compare(title + ' drift ' + 'XYZ'[k], dt * vel[k], sum[k], (5 * sigma) / Math.sqrt(size), 'um')
  compare(title + ' centred MSD', 3 * sigma ** 2, msd, 5 * sigma ** 2 * Math.sqrt(6 / size), 'um2')
}
const baseline = proteins.map((p) => mobility(p, { R: 3.3, mu: 2.5, ms: 50 }))
fs.writeFileSync(
  'organ/structure-diffusion.csv',
  csv([Object.keys(baseline[0]), ...baseline.map(Object.values)]),
)
fs.writeFileSync('organ/laws.csv', csv([Object.keys(controls[0]), ...controls.map(Object.values)]))
console.log(controls.length, 'limiting cases passed')
