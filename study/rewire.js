// Exploratory topology control: keep all points, the spanning tree, and
// every vertex degree. Trade endpoints only among short, non-tree edges.
import { Random } from '../mouse/simulation.js'
import { distance3 } from '../organ/anatomy.js'
import { rngShuffle } from '../organ/seed.js'
export function rewire(nodes, edges, unit, seed, n = 24) {
  const keep = edges.map((e) => ({ ...e })),
    k = (a, b) => Math.min(a, b) * nodes.length + Math.max(a, b)
  const keys = new Set(keep.map((e) => k(e.i, e.j)))
  const rng = new Random(seed ^ 0x718e9)
  const eligible = keep.map((e, i) => i).filter((i) => !keep[i].tree)
  const pool = []
  for (const i of eligible)
    for (const j of eligible) {
      if (i >= j) continue
      const x = keep[i],
        y = keep[j]
      if (new Set([x.i, x.j, y.i, y.j]).size !== 4) continue
      for (const [a, b] of [
        [y.i, y.j],
        [y.j, y.i],
      ]) {
        if (keys.has(k(x.i, a)) || keys.has(k(x.j, b))) continue
        const dx = distance3(nodes[x.i], nodes[a]) * unit,
          dy = distance3(nodes[x.j], nodes[b]) * unit
        if (Math.max(dx, dy) > 44 || Math.abs((dx + dy) / (x.d + y.d) - 1) > 0.24) continue
        pool.push([i, j, x.i, a, x.j, b, dx, dy])
      }
    }
  const used = new Set()
  for (const [i, j, a, b, c, d, da, db] of rngShuffle(pool, rng)) {
    if (used.has(i) || used.has(j) || keys.has(k(a, b)) || keys.has(k(c, d))) continue
    used.add(i)
    used.add(j)
    keys.add(k(a, b))
    keys.add(k(c, d))
    keep[i] = { ...keep[i], i: Math.max(a, b), j: Math.min(a, b), rest: da, d: da }
    keep[j] = { ...keep[j], i: Math.max(c, d), j: Math.min(c, d), rest: db, d: db }
    if (used.size === 2 * n) break
  }
  if (used.size !== 2 * n)
    throw Error('Insufficient eligible edges ' + used.size + ' / ' + pool.length)
  return keep
}
