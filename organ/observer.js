import { maskPoints } from '../study/mask.js'
import { Assay } from '../boundary/assay.js'
// Probe centres remain in the reference tissue. Rebuild neighborhoods for moving cells.
// Packet mode has no single-cell follicle assessment.
export function sample(sim, prior, tissue = false) {
  if (sim.packet !== 1 || sim.cfg.length !== 252) return null
  const s = sim.unit
  const point = (a, id) => ({ id, x: a.x * s, y: a.y * s, z: a.z * s, fdc: a.fdc })
  const cells = sim.cells.filter((c) => c.t < 2)
  let a = new Assay({ sites: cells.map(point), frc: sim.nodes.map(point), s })
  if (tissue) a = maskPoints(a)
  if (prior) {
    a.last = prior.last
    a.steps = prior.steps
    a.tracks = prior.tracks
  }
  const measures = a.sample(Int8Array.from(cells, (c) => c.t)).map((r) => r.measures)
  return { last: a.last, steps: a.steps, tracks: a.tracks, measures }
}
