import fs from 'node:fs'
import { calibrate, reference, spatialView, predictor } from './integrate.js'
import { roleOf, detect, loadTable, parseText, csv } from './data.js'
import { random } from '../naive/tissue.js'
import { live } from './live.js'
import { compute, spotSize, slice } from './hex.js'
const all = ['sc_mouse', 'visium_pbs', 'rodda'].flatMap((file) => {
  const a = parseText(fs.readFileSync('atlas/examples/' + file + '.csv', 'utf8'))
  return loadTable(a, detect(a.header)).map((d) => ({ ...d, key: file + d.sample }))
})
const ref = reference(all)
const cfg = calibrate(all, { bt: true, frc: true, spatial: true, blend: 0.5 })
const spatial = all.find((d) => d.kind === 'spot'),
  s = spatialView(spatial, ref)
s.kind = 'spot'
const g = compute(s, spotSize(s), 'bt', ref, '')
const r = random(32755)
const cv = []
for (const [i, j] of [
  [0, 1],
  [1, 0],
]) {
  const ref = reference([all[i]]),
    test = all[j],
    d = { ...test, typed: false, kind: 'spot' }
  const model = predictor(d, ref)
  const pool = test.rows.filter((x) => model.keys.includes(roleOf(test, x.label)))
  // Draw a fixed number per pseudospot. Equal weight for each normalized cell.
  for (let z = 0; z < 200; z++) {
    const cells = Array.from({ length: 30 }, () => pool[Math.floor(r() * pool.length)])
    const v = d.genes.map((_, k) => cells.reduce((n, x) => n + x.v[k], 0) / cells.length)
    const { fractions, error } = model.fit({ v })
    const bt = cells.filter((c) => ['B', 'T'].includes(roleOf(test, c.label)))
    const actual = bt.filter((c) => roleOf(test, c.label) === 'B').length / bt.length
    const predicted = fractions.Unk ? null : fractions.B / (fractions.B + fractions.T)
    cv.push({
      train: all[i].sample,
      test: test.sample,
      z,
      actual,
      predicted,
      error,
      abs: Number.isFinite(predicted) ? Math.abs(predicted - actual) : null,
    })
  }
}
const rows = cv.filter((x) => Number.isFinite(x.abs))
const report = {
  fit: s.pred.keys,
  pitch: g.pitch,
  bins: g.bins.size,
  unmapped: s.items.filter((x) => x.weights.Unk).length,
  meanFitError: s.items.reduce((n, x) => n + x.err, 0) / s.items.length,
  estimates: rows.length,
  MAE: rows.reduce((s, v) => s + v.abs, 0) / rows.length,
  config: cfg,
}
console.log(JSON.stringify(report))
fs.writeFileSync('atlas/audit.json', JSON.stringify(report, null, 2))
fs.writeFileSync('atlas/cv.csv', csv([Object.keys(cv[0]), ...cv.map((x) => Object.values(x))]))
if (process.argv[2]) {
  const result = []
  for (const arm of ['base', 'calibrated']) {
    const parameters = arm === 'base' ? undefined : cfg.parameters
    const sim = { frames: [], parameters }
    live(
      'strong',
      +process.argv[2],
      600,
      (v) => {
        if (v.geometry) Object.assign(sim, v)
        if (v.frame) {
          sim.frames.push(v.frame)
          const view = slice(sim, sim.frames.length - 1, 'xy', 0, 24)
          const hex = compute(view, 12, 'bt', ref, '')
          const cells = view.items
          result.push({
            arm,
            seed: sim.seed,
            minute: v.frame.time,
            nB: sim.geometry.summary.b0,
            nT: sim.geometry.summary.t0,
            slice: cells.length,
            B: cells.filter((x) => x.label === 'B').length,
            T: cells.filter((x) => x.label === 'T').length,
            hexes: hex.bins.size,
            ...v.frame.stats[1],
          })
        }
      },
      parameters,
    )
  }
  fs.writeFileSync('atlas/paired.csv', csv([Object.keys(result[0]), ...result.map(Object.values)]))
  console.log([result[60], result[121]])
}
