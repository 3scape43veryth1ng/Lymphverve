// Optional post-luminal assay. Quantitative delays and DC weights are hypotheses.
import { Random } from '../mouse/simulation.js'
export class Portals {
  constructor(m, enabled) {
    this.r = new Random(31991)
    this.enabled = enabled
    this.traffic = []
    this.choices = new Map()
    for (const lane of m.env.lanes) {
      // The same FRC pores are offered to both lineages, independently of the EC arrest site.
      const list = []
      for (const i of lane) {
        const p = m.slots[i]
        const w = p.dcCue > 0 ? 4 : 1
        for (let k = 0; k < w; k++) list.push(i)
      }
      this.choices.set(lane, list)
    }
  }
  enter(m, q) {
    if (!this.enabled) return
    q.cross = q.delay
    q.delay += 1 + Math.floor(this.r.next() * 4)
    q.lane = this.choices.get(q.lane)
  }
  release(m, q, i) {
    if (i < 0) return
    this.traffic.push([q.a.kind, i, m.slots[i].dcCue > 0, m.minute - q.a.stopped])
  }
}
