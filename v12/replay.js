// Inspect tissue organization in saved frames without supplying coordinates to the simulation.
import { observer } from './observer.js'
import { check } from './engine.js'

export function replay(result, footprints = null) {
  const slots = result.geometry.slots.map(([x, y, z], id) => ({
    id,
    x: x / 0.36,
    y: y / 0.36,
    z: z / 0.36,
  }))
  const model = {
    slots,
    nodes: result.geometry.nodes.map(([x, y, z]) => ({ x: x / 0.36, y: y / 0.36, z: z / 0.36 })),
    occ: Array(slots.length),
  }
  const read = observer(model)
  const first = result.rows[0]
  const initial = new Set(result.snapshots[0].rows.map((a) => a[0]))
  const surface = []
  for (const f of result.snapshots) {
    model.occ.fill(null)
    let original = 0,
      returned = 0
    for (const [id, t, i, , , visits] of f.rows) {
      if (model.occ[i]) throw Error('Duplicate position')
      model.occ[i] = { t }
      if (initial.has(id)) original++
      if (visits > 1) returned++
    }
    f.fdc.forEach((v, i) => (model.nodes[i].fdc = v))
    const row = result.rows[f.minute / 10]
    check(row, first)
    const footprint = footprints ? new Set() : null
    const actual = read(model, false, footprint)
    if (footprints) footprints.set(f.minute / 60, footprint)
    // Frames are spaced six hours apart. Recompute candidates, never interpolate persistence.
    const verified = Number(actual.tissue70_candidates === row.tissue70_candidates)
    surface.push({
      hour: f.minute / 60,
      verified,
      observed: row.tissue70_candidates,
      replayed: actual.tissue70_candidates,
      original,
      returned,
      innerB: row.innerB,
      outerB: row.outerB,
    })
  }
  return surface
}
