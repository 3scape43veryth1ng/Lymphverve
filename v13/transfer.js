import fit from './readout.json' with { type: 'json' }
import { clamp } from '../organ/anatomy.js'
// A sensitivity calculation around a sampled profile. It is never fed back as a measurement.
export function transfer(row, markers, atlas) {
  const model = fit.models[atlas[1]]
  if (!model) return []
  const inputs = fit.features.map((k) => atlas[4 + row.genes.indexOf(k)])
  const current = fit.features.map((k, i) => {
    const value = markers[row.markers.indexOf(k)]
    const basal =
      { Ccr7: atlas[1] === 'B' ? 0.19 : 1, Cxcr5: atlas[1] === 'B' ? 0.93 : 0.09, S1pr1: 1 }[k] ?? 0
    return clamp(inputs[i] + (value - basal) * model.spread[i], 0, model.max[i])
  })
  return fit.targets.map((k, j) => {
    const predict = (x) =>
      Math.max(
        0,
        x.reduce((z, v, i) => z + (v - model.center[i]) * model.coeff[i][j], model.mean[j]),
      )
    const base = predict(inputs),
      value = predict(current)
    return {
      gene: k,
      base,
      value,
      delta: value - base,
      error: model.rmse[j],
      improved: model.rmse[j] < model.base[j],
    }
  })
}
