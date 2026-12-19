// Reuse the v8 assay, accelerating the repeated readout with a static probe grid.
// Only point generation / membership changes for optional sensitivity checks.
import { Assay } from '../boundary/assay.js'
import { radius2 } from '../organ/anatomy.js'
import { d2 } from '../naive/tissue.js'
const cache = new Map()
export function reader(sim, options = {}) {
  const { shift = [0, 0, 0], R = 32, faces = false, bMin = 50 } = options
  const key = JSON.stringify([shift, faces, sim.s])
  if (!cache.has(key)) {
    const index = new Map(),
      centers = []
    for (let j = -13; j <= 13; j++)
      for (let k = -14; k <= 14; k++)
        for (let l = -8; l <= 8; l++) {
          const x = 12 * j + shift[0],
            y = 12 * k + shift[1],
            z = 12 * l + shift[2]
          if (radius2(x / sim.s, y / sim.s, z / sim.s) > 1) continue
          const p = { id: centers.length, x, y, z, links: [] }
          for (const q of centers)
            if (d2(p, q) <= (faces ? 144 : 324)) {
              q.links.push(p.id)
              p.links.push(q.id)
            }
          index.set(j * 4096 + k * 64 + l, p.id)
          centers.push(p)
        }
    cache.set(key, { centers, index })
  }
  const { centers, index } = cache.get(key)
  const points = centers.map((p) => ({ ...p, group: [] }))
  for (const a of sim.sites) {
    const x = a.x - shift[0],
      y = a.y - shift[1],
      z = a.z - shift[2]
    const x1 = Math.floor((x + R) / 12),
      y1 = Math.floor((y + R) / 12),
      z1 = Math.floor((z + R) / 12)
    for (let j = Math.ceil((x - R) / 12); j <= x1; j++)
      for (let k = Math.ceil((y - R) / 12); k <= y1; k++)
        for (let l = Math.ceil((z - R) / 12); l <= z1; l++) {
          const i = index.get(j * 4096 + k * 64 + l)
          if (i !== undefined && d2(points[i], a) <= R * R) points[i].group.push(a.id)
        }
  }
  const a = Object.create(Assay.prototype)
  Object.assign(a, {
    sim,
    points,
    labels: new Int8Array(sim.sites.length),
    last: [],
    steps: 0,
    tracks: 0,
  })
  if (bMin !== 50)
    a.samples = function () {
      for (const p of this.points) {
        let b = 0
        for (const i of p.group) b += this.labels[i]
        p.fraction = b >= bMin ? b / p.group.length : 0
      }
    }
  return a
}
