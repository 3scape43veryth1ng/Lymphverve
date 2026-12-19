import packing from './packing.json' with { type: 'json' }
export { packing }
import { Grid, flow, radius2, clamp } from '../mouse/flow.js'
import reference from './reference.json' with { type: 'json' }
export { reference, clamp }
export const volumeScale = 0.36
export const d2 = (a, b) => (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
export function random(seed) {
  let x = seed | 0 || 1
  return () => {
    x ^= x << 13
    x ^= x >>> 17
    x ^= x << 5
    return (x >>> 0) / 4294967296
  }
}
export function shuffle(a, r) {
  for (let i = a.length - 1; i > 0; i--) {
    const j = (r() * (i + 1)) | 0
    const t = a[i]
    a[i] = a[j]
    a[j] = t
  }
  return a
}
export const order = (n, r) =>
  shuffle(
    Int32Array.from({ length: n }, (_, i) => i),
    r,
  )
export const mean = (x) => x.reduce((a, b) => a + b, 0) / x.length
export const median = (x) => {
  const v = Array.from(x).sort((a, b) => a - b),
    i = v.length >> 1
  return v.length % 2 ? v[i] : (v[i] + v[i - 1]) / 2
}
const g = new Grid(),
  hyd = flow(g)
const offsets = []
for (let a = -1; a <= 1; a++)
  for (let b = -1; b <= 1; b++)
    for (let c = -1; c <= 1; c++) if (a * a + b * b + c * c === 2) offsets.push([a, b, c])
const key = (a, b, c) => a + 128 * b + 16384 * c
// Positions on an FCC lattice. One body at most per site, no homotypic bond energy.
export function tissue(cfg) {
  const rand = random(cfg.seed ^ 0x69c53a36),
    sites = [],
    map = new Map()
  const density = cfg.normal ? median(packing.rows.map((v) => v.areaDensity)) : reference.density
  const rho = (density / cfg.depth) * 1e-6
  const gap = Math.cbrt((Math.SQRT2 * 0.84) / rho),
    h = gap / Math.SQRT2
  const s = volumeScale * cfg.size
  for (let i = -33; i <= 33; i++)
    for (let j = -38; j <= 38; j++)
      for (let k = -23; k <= 23; k++) {
        if ((i + j + k) & 1) continue
        const x = i * h,
          y = j * h,
          z = k * h
        if (radius2(x / s, y / s, z / s) > 1) continue
        const id = sites.length
        map.set(key(i, j, k), id)
        const v = g.at(x / s, y / s, z / s)
        sites.push({
          x,
          y,
          z,
          i,
          j,
          k,
          id,
          near: [],
          edge: [],
          u: hyd.v[0][v],
          v: hyd.v[1][v],
          w: hyd.v[2][v],
          reg: g.region[v],
          P: hyd.P[v],
        })
      }
  const N = sites.length,
    V = (N * gap ** 3) / Math.SQRT2
  const frc = [],
    nF = Math.round(V * 0.000062),
    chosen = new Set()
  for (const id of order(N, rand)) {
    const p = sites[id]
    if (frc.some((a) => d2(a, p) < 13.6 ** 2)) continue
    chosen.add(id)
    frc.push({
      ...p,
      index: frc.length,
      links: [],
      pipes: [],
      lt: 0,
      tnf: 0,
      fdc: 0,
      mrc: 0,
      high: 0,
      low: 1,
      antigen: 0,
    })
    if (frc.length === nF) break
  }
  // First a spanning tree, then local contacts. Conduit junctions and FRC cell bodies
  // differ in vivo. The synthetic sparse subgraph matches only the mean conduit degree.
  const all = [],
    edges = [],
    parent = frc.map((_, i) => i)
  const root = (i) => {
    while (parent[i] !== i) i = parent[i]
    return i
  }
  for (const a of frc)
    for (const b of frc)
      if (a.index < b.index) all.push({ a, b, dist: Math.sqrt(d2(a, b)), jitter: rand() })
  all.sort((a, b) => a.dist - b.dist || a.jitter - b.jitter)
  for (const e of all) {
    const i = root(e.a.index),
      j = root(e.b.index)
    if (i !== j) {
      parent[i] = j
      edges.push(e)
      e.tree = true
    }
  }
  for (const e of all) {
    if (edges.length >= Math.round((cfg.degree * nF) / 2)) break
    if (!e.tree) edges.push(e)
  }
  const channels = Math.round((reference.conduitDegree * nF) / 2)
  for (const [i, e] of edges.entries()) {
    const { a, b } = e
    a.links.push(b)
    b.links.push(a)
    e.pipe = i < channels
    if (e.pipe) {
      a.pipes.push(b)
      b.pipes.push(a)
    }
    e.ax = (b.x - a.x) / e.dist
    e.ay = (b.y - a.y) / e.dist
    e.az = (b.z - a.z) / e.dist
  }
  const nearest = frc.map((p) => Math.min(...p.links.map((q) => Math.sqrt(d2(p, q)))))
  const clustering = mean(
    frc.map(
      (p) =>
        p.links.reduce((n, q) => n + q.links.filter((r) => p.links.includes(r)).length, 0) /
        Math.max(1, p.links.length * (p.links.length - 1)),
    ),
  )
  // A compact Gaussian kernel stores the closest eight stromal contributors.
  // Surface signals use the exact projection onto the nearest soma or process.
  for (const p of sites) {
    let best = 1e9,
      cloud = []
    for (const a of frc) {
      const d = d2(p, a)
      if (d < best) {
        best = d
        p.a = p.b = a
        p.t = 0
        p.axis = null
      }
      if (d < 55 ** 2) cloud.push([a, d])
    }
    cloud.sort((a, b) => a[1] - b[1])
    cloud.length = Math.min(8, cloud.length)
    if (!cloud.length) cloud.push([p.a, best])
    let mass = 0
    for (const item of cloud) {
      item[1] = Math.exp(-item[1] / (2 * 16 ** 2))
      mass += item[1]
    }
    for (const item of cloud) item[1] /= mass
    p.sources = cloud
    p.soma = p.a
    let gapTo = Math.sqrt(best) - 4
    for (const e of edges) {
      const x = p.x - e.a.x,
        y = p.y - e.a.y,
        z = p.z - e.a.z
      if (x * x + y * y + z * z > (e.dist + gapTo + 1.5) ** 2) continue
      const t = clamp(x * e.ax + y * e.ay + z * e.az, 0, e.dist)
      const q = Math.sqrt((x - e.ax * t) ** 2 + (y - e.ay * t) ** 2 + (z - e.az * t) ** 2) - 1.3
      if (q < gapTo) {
        p.a = e.a
        p.b = e.b
        p.t = t / e.dist
        p.axis = e
        gapTo = q
      }
    }
    p.gap = gapTo
    for (const [i, j, k] of offsets) {
      const id = map.get(key(p.i + i, p.j + j, p.k + k))
      if (id === undefined) continue
      const q = sites[id]
      p.near.push(id)
      const a = p.axis
      const dot = a ? Math.abs((a.ax * i + a.ay * j + a.az * k) * 0.70710678) : 0
      p.edge.push([0.62 + dot * 0.72, (p.u * i + p.v * j + p.w * k) * 0.70710678])
    }
  }
  const summary = {
    N,
    volume_um3: V,
    spacing: gap,
    nF: frc.length,
    edges: edges.length,
    degree: (2 * edges.length) / frc.length,
    medDegree: median(frc.map((a) => a.links.length)),
    clustering,
    frcNN: mean(nearest),
    pipes: channels,
    pipeDegree: (2 * channels) / nF,
    flowError: hyd.err,
  }
  return { sites, frc, edges, chosen, s, gap, summary }
}
