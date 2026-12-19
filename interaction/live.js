import { Simulation as Base } from './simulation.js'
import { assess, summaries, directed } from '../follicle/detector.js'
export * from './simulation.js'
// Read-only observer at fixed sampling times. Nothing here changes cell dynamics.
export class Simulation extends Base {
  constructor(cfg, custom) {
    super(cfg, custom)
    this.regions = []
    this.detect()
  }
  step() {
    super.step()
    if (this.time % 120 === 0) this.detect()
    else if (this.time % 10 === 0) this.fields()
  }
  detect() {
    this.regions = assess(this.cells, this.scale, this.regions)
    this.scanTime = this.time
    this.scanScale = this.scale
    this.coreIds = new Set(this.regions.flatMap((r) => r.ids))
    this.fields()
  }
  fields() {
    let nB = 0,
      nT = 0,
      fdc = 0
    for (const c of this.cells) {
      if (c.t === 1) nB++
      else if (c.t === 0) nT++
      else if (c.t === 5 && c.w[3] >= 0.5) fdc++
    }
    const last = this.history.at(-1)
    Object.assign(last, directed(last, nB, nT), summaries(this.regions), {
      fdc,
      scan_time: this.scanTime,
    })
  }
}
