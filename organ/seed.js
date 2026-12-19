import { grid8 as g, clamp, radius2, distance3, inner } from './anatomy.js'
import { Random } from '../mouse/simulation.js'
import packing from '../naive/packing.json' with { type: 'json' }
const readings = packing.rows.map((p) => p.areaDensity).sort((a, b) => a - b)
export const density = (readings[Math.floor(readings.length / 2)] / 8) * 1e-6
export const diameter = [6.6, 6.9, 8.5, 8.6, 7.7]
export const typicalScale = 0.36
export function rngShuffle(a, r) {
  for (let i = a.length - 1; i > 0; i--) {
    const j = (r.next() * (i + 1)) | 0
    const b = a[i]
    a[i] = a[j]
    a[j] = b
  }
  return a
}
export function cell(seed, uid, t, p, source, entry = -1, motionSeed = seed) {
  const rand = new Random(seed ^ Math.imul(uid + 13, 0x151231))
  const { x, y, z } = p
  const radiusDraw = rand.next()
  if (motionSeed !== seed) {
    rand.seed = (motionSeed ^ Math.imul(uid + 13, 0x151231)) >>> 0
    rand.next() // reserve the old radius draw in the motion stream
  }
  return {
    uid,
    t,
    source,
    entry,
    rand,
    x,
    y,
    z,
    bx: x,
    by: y,
    bz: z,
    i: g.at(x, y, z),
    rad: 0.5 * diameter[t] * (0.96 + 0.08 * radiusDraw),
    u: rand.norm(),
    v: rand.norm(),
    w: rand.norm(),
    fx: 0,
    fy: 0,
    fz: 0,
    speed: 0,
    path: 0,
    birth: 0,
    n: 0,
    bb: 0,
    tt: 0,
    dc: 0,
    st: 0,
    adh: 0,
    available: 1,
    r7: 0,
    r5: 0,
    erk: 0,
    akt: 0,
    nfk: 0,
    src: 0,
    lt: 0,
    high: 0,
    low: 1,
    mrc: 0,
    fdc: 0,
    cx: 0,
    c19: 0,
    c21: 0,
    tnf: 0,
    traction: 0,
    strain: 0,
    dcTone: 0,
    yap: 0,
    degree: 0,
    art: 0,
    age: 0,
    rank: -1,
  }
}
export function network(nodes, unit) {
  const all = [],
    edges = [],
    set = nodes.map((a, i) => i)
  const root = (i) => {
    while (set[i] !== i) i = set[i]
    return i
  }
  for (let i = 0; i < nodes.length; i++) {
    const a = nodes[i]
    a.rank = i
    for (let j = 0; j < i; j++) {
      const b = nodes[j],
        r = distance3(a, b) * unit
      if (r < 55) all.push({ i, j, d: r, rest: r, strain: 0, force: 0, tree: false })
    }
  }
  all.sort((a, b) => a.d - b.d)
  const join = (e) => {
    nodes[e.i].degree++
    nodes[e.j].degree++
    edges.push(e)
  }
  for (const e of all) {
    const a = root(e.i),
      b = root(e.j)
    if (a === b) continue
    set[a] = b
    e.tree = true
    join(e)
  }
  if (edges.length !== nodes.length - 1) throw Error('Disconnected FRC network.')
  for (const e of all) {
    if (edges.length >= 4 * nodes.length) break
    if (!e.tree && nodes[e.i].degree < 13 && nodes[e.j].degree < 13) join(e)
  }
  return edges
}
const nbr = []
for (let i = -1; i <= 1; i++)
  for (let j = -1; j <= 1; j++)
    for (let k = -1; k <= 1; k++) if (i * i + j * j + k * k === 2) nbr.push(i + 128 * j + 16384 * k)
export function initial(cfg, unit, share, vacancies = null) {
  const r = new Random(cfg.seed),
    pick = new Random(cfg.seed ^ 0x3554)
  // FCC is used only to find well-spaced candidates. Nothing is pinned to this lattice.
  const gap = Math.cbrt((Math.SQRT2 * 0.825) / density),
    d = gap / (unit * Math.SQRT2),
    sites = [],
    lookup = new Map()
  const jitter = () => d * (r.next() - 0.5) * 0.115
  for (let a = -Math.ceil(290 / d); a <= Math.ceil(290 / d); a++)
    for (let b = -Math.ceil(350 / d); b <= Math.ceil(350 / d); b++)
      for (let c = -Math.ceil(198 / d); c <= Math.ceil(198 / d); c++) {
        if ((a + b + c) & 1) continue
        const x = a * d + jitter(),
          y = b * d + jitter(),
          z = c * d + jitter()
        const q = Math.sqrt(radius2(x, y, z))
        if (q > inner - 0.012) continue
        const i = g.at(x, y, z)
        if (g.insideVessel(x, y, z, i, 2.25 / unit) || g.sDist[i] < -4) continue
        const p = {
          x,
          y,
          z,
          i,
          q,
          key: a + 128 * b + 16384 * c,
          busy: false,
          next: [],
          guide: 0,
          gate: 0,
        }
        lookup.set(p.key, p)
        sites.push(p)
      }
  const order = rngShuffle(sites.slice(), r)
  const volume = (sites.length * gap ** 3) / Math.SQRT2,
    N = Math.round(density * volume)
  const nodes = [],
    cells = [],
    add = (p, k, src, gate) => {
      p.busy = true
      const a = cell(
        cfg.sizeSeed ?? cfg.seed,
        cells.length + 1,
        k,
        p,
        src,
        gate,
        cfg.motionSeed ?? cfg.seed,
      )
      cells.push(a)
      return a
    }
  const nf = Math.round(volume * 0.000062)
  for (const p of order) {
    if (
      nodes.some(
        (a) => ((p.x - a.x) ** 2 + (p.y - a.y) ** 2 + (p.z - a.z) ** 2) * unit * unit < 13.6 ** 2,
      )
    )
      continue
    p.anchor = true
    nodes.push(add(p, 4, 'FRC'))
    if (nodes.length === nf) break
  }
  const edges = network(nodes, unit)
  // Measured anchor spacing and local stromal contacts, no label-specific geometry.
  for (const p of sites) {
    for (const delta of nbr) {
      const a = lookup.get(p.key + delta)
      if (a) {
        p.next.push(a)
        if (a.busy) p.guide++
      }
    }
  }
  const open = order.filter((p) => !p.busy)
  const assign = (n, t, score, source) => {
    const q = open.filter((p) => !p.busy)
    for (const p of q)
      p.weight =
        cfg.init === 'uniform'
          ? r.next()
          : score(p) + 0.22 * Math.log(-Math.log(0.00001 + 0.99998 * r.next()))
    q.sort((a, b) => a.weight - b.weight)
    for (const p of q.slice(0, n)) add(p, t, cfg.init === 'uniform' ? 'Random' : source)
  }
  assign(
    Math.round(N * 0.023),
    3,
    (p) => (inner - p.q) * 3.6 + Math.min(0.9, Math.max(0, g.sDist[p.i]) * 0.013),
    'Near sinus',
  )
  assign(
    Math.round(N * 0.033),
    2,
    (p) => 0.9 * (inner - p.q) + (0.38 * (p.x + 240)) / 400 - 0.13 * p.guide,
    'Lymph / stroma',
  )
  const seeds = g.entry.map((l) => l.p[6])
  for (const p of open) {
    if (p.busy) continue
    let best = Infinity
    for (let j = 0; j < seeds.length; j++) {
      const a = seeds[j],
        v = (p.x - a[0]) ** 2 + (p.y - a[1]) ** 2 + (p.z - a[2]) ** 2
      if (v < best) {
        best = v
        p.gate = j
      }
    }
    p.entryDist = Math.sqrt(best)
  }
  const free = open.filter((p) => !p.busy)
  const portals = seeds
    .map((s, j) =>
      free
        .filter((p) => p.gate === j)
        .sort((a, b) => a.entryDist - b.entryDist)
        .slice(0, 14),
    )
    .filter((a) => a.length)
  const nl = N - cells.length,
    nB = Math.round(nl * share)
  const labels = rngShuffle(
    Array.from({ length: nl }, (_, i) => +(i < nB)),
    pick,
  )
  const lymph = []
  let fallback = 0
  for (let j = 0; j < nl; j++) {
    const type = labels[j]
    if (cfg.init === 'uniform') {
      lymph.push(add(free[j], type, 'Random'))
      continue
    }
    // A stochastic arrival route, not physical clock time. Both lineages start at the same HEVs.
    const start = r.pick(r.pick(portals))
    let p = start,
      prev = null
    const length = 4 + Math.floor(64 * r.next())
    for (let k = 0; k < length; k++) {
      let best = -1e20,
        v = null
      for (const h of p.next) {
        if (h.anchor) continue
        const score =
          Math.log(Math.max(1e-8, r.next())) -
          (h.busy ? 0.45 : 0) -
          (prev === h ? 0.64 : 0) +
          h.guide * (type === 0 ? 0.085 : 0.027)
        if (score > best) {
          v = h
          best = score
        }
      }
      if (!v) break
      prev = p
      p = v
    }
    if (p.busy) {
      const other = p.next.filter((v) => !v.busy)
      if (other.length) p = r.pick(other)
      else {
        fallback++
        let best = Infinity,
          chosen
        for (const v of free) {
          if (v.busy) continue
          const q = (v.x - p.x) ** 2 + (v.y - p.y) ** 2 + (v.z - p.z) ** 2
          if (q < best) {
            chosen = v
            best = q
          }
        }
        p = chosen
      }
    }
    lymph.push(add(p, type, 'HEV path', start.gate))
  }
  if (cfg.init === 'shuffle') {
    const perm = rngShuffle(labels.slice(), new Random(cfg.seed ^ 0x99101))
    for (let j = 0; j < lymph.length; j++) {
      const c = lymph[j],
        next = perm[j]
      c.rad *= diameter[next] / diameter[c.t]
      c.t = next
      c.source = 'Reassigned at fixed coordinates'
    }
  }
  if (vacancies) for (const p of sites) if (!p.busy) vacancies.push({ x: p.x, y: p.y, z: p.z })
  const initial = {
    candidates: sites.length,
    volume,
    density: (N / volume) * 1e9,
    nB,
    nT: nl - nB,
    N,
    nFRC: nodes.length,
    edgeCount: edges.length,
    meanDegree: (2 * edges.length) / nodes.length,
    fallback,
    gates: portals.length,
  }
  return { cells, nodes, edges, initial }
}
