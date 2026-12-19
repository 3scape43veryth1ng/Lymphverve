// The detector is read-only. Empty lattice sites have label -1.
import { reader } from '../study/probes.js'
import { maskPoints } from '../study/mask.js'
import { s } from './initial.js'
import { radius2 } from '../organ/anatomy.js'
export function observer(model) {
  const point = ({ x, y, z }, id) => ({ x: x * s, y: y * s, z: z * s, id, fdc: 0 })
  const sim = { s, sites: model.slots.map(point), frc: model.nodes.map(point) }
  const all = reader(sim),
    tissue = maskPoints(all)
  const labels = new Int8Array(sim.sites.length)
  const order = Int32Array.from(
    model.slots
      .map((a) => a.id)
      .sort((i, j) => {
        const r = (a) => radius2(a.x, a.y, a.z)
        return r(model.slots[i]) - r(model.slots[j])
      }),
  )
  return (m, whole = false, footprint = null) => {
    let n = 0
    for (const [i, a] of m.occ.entries()) {
      labels[i] = a ? a.t : -1
      if (a) n++
    }
    let k = 0,
      inner = 0,
      outer = 0
    const third = Math.floor(n / 3)
    for (const i of order) {
      if (labels[i] < 0) continue
      if (k < third) inner += labels[i]
      if (k >= n - third) outer += labels[i]
      k++
    }
    for (const [i, a] of m.nodes.entries()) sim.frc[i].fdc = a.fdc
    const output = { innerB: inner / third, outerB: outer / third }
    for (const assay of whole ? [tissue, all] : [tissue]) {
      const rows = assay.sample(labels)
      for (let i = 0; i < 3; i++) {
        const r = rows[i],
          key = (assay === all ? 'all' : 'tissue') + (65 + 5 * i)
        output[key + '_minutes'] = r.measures.minutes
        output[key + '_candidates'] = r.regions.filter((x) => x.fdc > 0).length
        output[key + '_giant'] = r.measures.giant
      }
    }
    if (footprint) {
      for (const p of tissue.points) if (p.fraction >= 0.7) footprint.add(p.id)
    }
    return output
  }
}
