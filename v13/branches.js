import { Random } from '../mouse/simulation.js'
import { clamp, grid8 as g, distance, radius2, M } from '../organ/anatomy.js'
import { s } from '../v12/initial.js'
// New tips start on existing cortical sinus segments. Only terminal edges can retract.
export class Branches {
  constructor(m, opt) {
    this.r = new Random(opt.F ^ 23571)
    this.enable = opt.branches
    this.born = 0
    this.pruned = 0
    this.serial = 0
    this.roots = g.lines.filter((l) => l.kind === 'sinus' && l.r === 8).map((l) => l.p.at(-1))
    this.edges = []
    this.paint = new Float64Array(M)
    const fluid = m.env.fluid
    const modify = fluid.modifyPermeability
    fluid.modifyPermeability = () => {
      modify()
      for (const i of g.active) fluid.K[i] *= 1 + 2 * this.paint[i]
    }
    for (const p of m.slots) p.baseWall = p.wall
    this.update(m)
  }
  spawn(start, parent) {
    const rng = this.r
    for (let k = 0; k < 10; k++) {
      let axis = [rng.norm(), rng.norm(), rng.norm()]
      const len = Math.hypot(...axis)
      axis = axis.map((x) => x / len)
      const end = start.map((v, i) => v + (axis[i] * 8) / s)
      const rad = radius2(...end)
      if (rad < 0.16 || rad > 0.82) continue
      if (this.edges.some((a) => Math.hypot(...end.map((v, i) => v - a.p[1][i])) * s < 5)) continue
      this.edges.push({ id: ++this.serial, parent, p: [start, end], kind: 'sinus', r: 4 })
      this.born++
      return
    }
  }
  step(m) {
    if (!this.enable || m.minute % 60) return
    const env = m.env
    const birth = 1 - Math.exp((-0.19 * env.vegf) / (1 + env.anti))
    const loss = 1 - Math.exp(-(0.004 + 0.042 * env.anti) / (1 + env.vegf))
    const old = this.edges
    const parentIds = new Set(old.map((e) => e.parent))
    const tips = old.filter((e) => !parentIds.has(e.id))
    const removed = new Set(tips.filter(() => this.r.next() < loss).map((e) => e.id))
    this.edges = old.filter((e) => !removed.has(e.id))
    this.pruned += removed.size
    for (const pos of this.roots) if (this.r.next() < birth) this.spawn(pos, 0)
    for (const e of tips)
      if (!removed.has(e.id) && this.r.next() < birth) {
        this.spawn(e.p[1], e.id)
        if (this.r.next() < 0.22) this.spawn(e.p[1], e.id)
      }
    if (removed.size || this.edges.length !== old.length) this.update(m)
  }
  update(m) {
    const e = m.env
    e.sinus = []
    this.paint.fill(0)
    for (const edge of this.edges)
      for (const i of g.active) {
        const d = (distance(g.pos[i], edge.p) - edge.r) * s
        this.paint[i] = Math.max(this.paint[i], clamp(1 - d / 12))
      }
    for (const p of m.slots) {
      p.wall = p.baseWall
      for (const edge of this.edges)
        p.wall = Math.min(p.wall, (distance([p.x, p.y, p.z], edge.p) - edge.r) * s)
      p.access = clamp((6.6 + 6 * (e.lymph - 1) - p.wall) / 2.6)
      if (p.wall < 16) e.sinus.push(p)
    }
  }
}
