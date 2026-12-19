// Geometry uses observed B and T locations only. FRC states are read after
// detection. It is never imported by the dynamical core.
export const rules = {
  base: { fraction: 0.7, core: 12, minimum: 30 },
  loose: { fraction: 0.65, core: 10, minimum: 24 },
  strict: { fraction: 0.75, core: 14, minimum: 36 },
}
export const d2 = (a, b) => (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
const dirs = []
for (let i = -1; i <= 1; i++)
  for (let j = -1; j <= 1; j++) for (let k = -1; k <= 1; k++) dirs.push(i + 32 * j + 1024 * k)
export function graph(cells, scale) {
  const pts = [],
    frc = [],
    strata = [[], [], [], []],
    links = [],
    head = new Int32Array(32 ** 3).fill(-1),
    next = new Int32Array(cells.length)
  for (const c of cells) {
    if (c.t !== 5 && c.t > 1) continue
    const p = { x: c.x * scale, y: c.y * scale, z: c.z * scale, uid: c.uid, t: c.t }
    if (c.t === 5) {
      p.f = c.w[3]
      frc.push(p)
      continue
    }
    const i = pts.length,
      h =
        Math.floor(p.x / 40) +
        32 * Math.floor(p.y / 40) +
        1024 * Math.floor(p.z / 40) +
        16 * (1 + 32 + 1024)
    links.push([])
    strata[c.reg].push(i)
    for (const u of dirs)
      for (let k = head[h + u]; k >= 0; k = next[k])
        if (d2(p, pts[k]) <= 1600) {
          links[k].push(i)
          links[i].push(k)
        }
    next[i] = head[h]
    head[h] = i
    pts.push(p)
  }
  return { pts, links, strata, frc, labels: Uint8Array.from(pts, (p) => p.t) }
}
export function detect(g, rule = rules.base, labels = g.labels) {
  const { pts, links, frc } = g,
    n = pts.length,
    core = new Uint8Array(n),
    result = []
  for (let i = 0; i < n; i++) {
    if (!labels[i] || links[i].length < rule.core) continue
    let b = 0
    for (const j of links[i]) b += labels[j]
    if (b >= rule.core && b >= rule.fraction * links[i].length) core[i] = 1
  }
  for (let i = 0; i < n; i++) {
    if (!core[i]) continue
    const q = [i]
    core[i] = 0
    for (let k = 0; k < q.length; k++)
      for (const j of links[q[k]])
        if (core[j]) {
          core[j] = 0
          q.push(j)
        }
    if (q.length < rule.minimum) continue
    const o = { x: 0, y: 0, z: 0 }
    for (const j of q) {
      o.x += pts[j].x
      o.y += pts[j].y
      o.z += pts[j].z
    }
    o.x /= q.length
    o.y /= q.length
    o.z /= q.length
    const ds = q.map((j) => d2(pts[j], o)).sort((a, b) => a - b)
    const r = Math.sqrt(ds[Math.ceil(0.8 * q.length) - 1])
    if (r < 20 || r > 100) continue
    // Reject a flat string or sheet using the determinant of the full covariance tensor.
    let a = 0,
      b = 0,
      c = 0,
      d = 0,
      e = 0,
      f = 0
    for (const j of q) {
      const x = pts[j].x - o.x,
        y = pts[j].y - o.y,
        z = pts[j].z - o.z
      a += x * x
      b += y * y
      c += z * z
      d += x * y
      e += x * z
      f += y * z
    }
    const shape =
      (27 * (a * b * c + 2 * d * e * f - a * f * f - b * e * e - c * d * d)) / (a + b + c) ** 3
    if (shape < 0.1) continue
    const R = Math.max(40, r)
    let all = 0,
      nb = 0,
      shell = 0,
      ns = 0
    for (let j = 0; j < n; j++) {
      const u = d2(pts[j], o)
      if (u <= R * R) {
        all++
        nb += labels[j]
      } else if (u > (R + 15) ** 2 && u <= (R + 65) ** 2) {
        shell++
        ns += labels[j]
      }
    }
    if (!all || shell < 12 || nb / all < rule.fraction || nb / all - ns / shell < 0.12) continue
    const near = frc.filter((p) => d2(o, p) <= (R + 20) ** 2)
    result.push({
      ...o,
      core: q.length,
      r,
      R,
      shape,
      nb,
      all,
      inside: nb / all,
      outside: ns / shell,
      near: near.length,
      fdc: near.filter((p) => p.f >= 0.5).length,
      ids: q.map((j) => pts[j].uid),
      streak: 1,
    })
  }
  return result.sort((a, b) => b.core - a.core)
}
export function connect(prev, now) {
  const edges = []
  for (let i = 0; i < prev.length; i++)
    for (let j = 0; j < now.length; j++) {
      const dist = d2(prev[i], now[j])
      if (dist <= 45 ** 2) edges.push([dist, i, j])
    }
  const used = new Set()
  for (const [, i, j] of edges.sort((a, b) => a[0] - b[0])) {
    if (used.has(i) || now[j].streak > 1) continue
    used.add(i)
    now[j].streak = prev[i].streak + 1
  }
  return now
}
export function assess(cells, scale, previous = []) {
  return connect(previous, detect(graph(cells, scale)))
}
function hash(x) {
  x ^= x >>> 16
  x = Math.imul(x, 0x7feb352d)
  x ^= x >>> 15
  x = Math.imul(x, 0x846ca68b)
  return (x ^ (x >>> 16)) >>> 0
}
// Fixed, pseudo-random priority per UID across frames, exact B totals by stratum.
export function alternate(g, salt) {
  const out = new Uint8Array(g.pts.length),
    keys = g.pts.map((p) => hash((p.uid + 1) ^ salt))
  for (const s of g.strata) {
    let n = 0
    for (const j of s) n += g.labels[j]
    const ids = s.slice().sort((a, b) => keys[a] - keys[b])
    for (let i = 0; i < n; i++) out[ids[i]] = 1
  }
  return out
}
export function summaries(found) {
  const stable = found.filter((o) => o.streak >= 3)
  return {
    candidate: found.length,
    persistent: stable.length,
    fdcNear: stable.filter((o) => o.fdc > 0).length,
    maxCore: Math.max(0, ...found.map((o) => o.core)),
    stableB: stable.reduce((s, o) => s + o.core, 0),
  }
}
export function directed({ bb, tt, bt }, nB, nT) {
  const p = (n, k) =>
    nB && nT && 2 * k + bt ? 100 * ((2 * k) / (2 * k + bt) - (n - 1) / (nB + nT - 1)) : null
  return { b_pp: p(nB, bb), t_pp: p(nT, tt) }
}
export function section(cells, scale) {
  // Volume sampled as parallel, non-overlapping 20 µm slabs. Pool in-plane pairs only.
  const pts = cells.filter((c) => c.t < 2),
    nB = pts.reduce((s, p) => s + p.t, 0),
    nT = pts.length - nB
  const slabs = new Map()
  const counts = [30, 45, 75, 150].map((r) => ({ r, bb: 0, tt: 0, bt: 0 }))
  for (const p of pts) {
    const z = Math.floor((p.z * scale) / 20)
    if (!slabs.has(z)) slabs.set(z, [])
    const rows = slabs.get(z)
    for (const q of rows) {
      const d = ((p.x - q.x) ** 2 + (p.y - q.y) ** 2) * scale ** 2
      if (d > 22500) continue
      for (let i = d <= 900 ? 0 : d <= 2025 ? 1 : d <= 5625 ? 2 : 3; i < 4; i++) {
        const c = counts[i]
        if (p.t !== q.t) c.bt++
        else if (p.t) c.bb++
        else c.tt++
      }
    }
    rows.push(p)
  }
  return counts.map((c) => ({ ...c, ...directed(c, nB, nT) }))
}
