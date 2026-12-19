import { grid8 as g, radius2, inner } from '../organ/anatomy.js'
export function accessible(x, y, z, s = 0.36, wall = true) {
  const a = x / s,
    b = y / s,
    c = z / s
  return radius2(a, b, c) <= inner * inner && (!wall || !g.insideVessel(a, b, c, g.at(a, b, c), 0))
}
export function maskPoints(ob, wall = true) {
  const old = ob.points
  const allowed = old.filter((q) => accessible(q.x, q.y, q.z, ob.sim.s, wall))
  const remap = new Int32Array(old.length).fill(-1)
  for (const [i, q] of allowed.entries()) remap[q.id] = i
  const points = allowed.map((q, id) => ({
    ...q,
    id,
    links: q.links.map((v) => remap[v]).filter((v) => v >= 0),
  }))
  // Changing the probe support invalidates all prior component IDs.
  return Object.assign(Object.create(Object.getPrototypeOf(ob)), ob, {
    points,
    last: [],
    tracks: 0,
    steps: 0,
  })
}
