import { roles, upper } from './data.js'
import { subtypes } from './integrate.js'
export const axes = { xy: [1, 0, 2], xz: [0, 2, 1], yz: [1, 2, 0] }
const root3 = Math.sqrt(3)
export function axial(x, y, pitch) {
  const r = (2 * y) / (root3 * pitch),
    q = x / pitch - r / 2,
    s = -q - r
  let Q = Math.round(q),
    R = Math.round(r),
    S = Math.round(s)
  const a = Math.abs(q - Q),
    b = Math.abs(r - R),
    c = Math.abs(s - S)
  if (a > b && a > c) Q = -R - S
  else if (b > c) R = -Q - S
  return [Q || 0, R || 0]
}
export const center = (q, r, pitch) => [pitch * (q + r / 2), (pitch * r * root3) / 2]
export const area = (p) => (p * p * root3) / 2
export const inSlice = (z, c, t) => z >= c - t / 2 && z < c + t / 2
export function winner(v) {
  let best = 0,
    k = 'Unk'
  for (const [a, n] of Object.entries(v))
    if (n > best + 1e-8) {
      k = a
      best = n
    } else if (n > 0 && Math.abs(n - best) < 1e-8) k = 'tie'
  return k
}
export function bounds(items) {
  let x0 = Infinity,
    y0 = Infinity,
    x1 = -Infinity,
    y1 = -Infinity
  for (const p of items) {
    x0 = Math.min(x0, p.x)
    x1 = Math.max(x1, p.x)
    y0 = Math.min(y0, p.y)
    y1 = Math.max(y1, p.y)
  }
  return { x0, x1, y0, y1 }
}
export function grid(items, pitch, origin = [0, 0]) {
  if (!Number.isFinite(pitch) || pitch <= 0) throw Error('Check grid pitch.')
  const bins = new Map()
  const [ox, oy] = origin
  for (const p of items) {
    const [q, r] = axial(p.x - ox, p.y - oy, pitch)
    const key = q + ',' + r
    let b = bins.get(key)
    if (!b) {
      const [x, y] = center(q, r, pitch)
      b = { q, r, key, x: x + ox, y: y + oy, n: 0, entries: [], counts: {}, err: 0, valid: 0 }
      bins.set(key, b)
    }
    b.n++
    b.entries.push(p)
    if (Number.isFinite(p.err)) {
      b.err += p.err
      b.valid++
    }
    for (const [kind, n] of Object.entries(p.weights)) b.counts[kind] = (b.counts[kind] || 0) + n
  }
  return bins
}
export function slice(sim, index, plane, depth, thick) {
  const g = sim.geometry,
    f = sim.frames[sim.organic ? 0 : index],
    items = []
  const [u, v, w] = axes[plane]
  const add = (id, kind, n) => {
    const p = g.sites[id]
    if (!inSlice(p[w], depth, thick)) return
    const pt = {
      id: sim.organic ? sim.organic[id].id : 'site-' + id,
      x: p[u],
      y: p[v],
      z: p[w],
      label: kind,
      weights: { [kind]: 1 },
      node: n,
    }
    items.push(pt)
  }
  if (sim.organic) sim.organic.forEach((c, i) => add(i, c.k, c.node))
  else {
    for (let i = 0; i < f.cells.length; i++) {
      if (f.cells[i] === '1') add(i, 'T')
      if (f.cells[i] === '2') add(i, 'B')
    }
    for (const i of g.dcs) add(i, 'DC')
    g.frc.forEach((id, j) => {
      const n = f.nodes[j]
      const k = n[0] >= 5000 ? 'FDC' : n[6] > 4000 ? 'MRC' : n[4] > n[5] ? 'high' : 'low'
      add(id, k, n)
    })
  }
  const lim = (g.axisLimits ??= [0, 1, 2].map((j) =>
    g.sites.reduce((L, p) => Math.max(L, Math.abs(p[j])), 0),
  ))
  return {
    items,
    unit: 'um',
    metric: sim.organic ? (sim.cfg.length === 1000 ? 'Aggregate particle' : 'Physical model cells') : 'Simulated cells',
    organic: !!sim.organic,
    segments: sim.anatomy?.(axes[plane], depth, thick),
    sim: true,
    plane,
    depth,
    thick,
    limit: lim[w],
    frame: f,
    parameters: sim.parameters,
    extent: { x0: -lim[u], x1: lim[u], y0: -lim[v], y1: lim[v] },
  }
}
export function spotSize(view) {
  if (view.pitch) return view.pitch
  const a = view.items,
    n = a.length
  if (!n) return 1
  const { x0, x1, y0, y1 } = bounds(a)
  const dx = (x1 + x0) / 2,
    dy = (y1 + y0) / 2
  let px = a[0],
    best = Infinity
  const dist = []
  for (const p of a) {
    const d = (p.x - dx) ** 2 + (p.y - dy) ** 2
    if (d < best || (d === best && (p.x < px.x || (p.x === px.x && p.y < px.y)))) {
      px = p
      best = d
    }
  }
  view.origin = [px.x, px.y]
  if (n < 5000)
    for (let i = 0; i < n; i += Math.max(1, Math.floor(n / 80))) {
      const p = a[i]
      let min = Infinity
      for (const b of a) {
        const d = (p.x - b.x) ** 2 + (p.y - b.y) ** 2
        if (d > 0 && d < min) min = d
      }
      if (Number.isFinite(min)) dist.push(Math.sqrt(min))
    }
  const fallback = Math.max(1, (Math.max(x1 - x0, y1 - y0) || 1) / 35)
  const chosen =
    view.metric === 'RNA mixture' || view.kind === 'spot'
      ? dist.sort((p, q) => p - q)[Math.floor(dist.length / 2)] || fallback
      : fallback
  view.pitch = Number(chosen.toPrecision(5))
  return view.pitch
}
export function measure(b, mode, view, ref, gene) {
  const w = b.counts
  if (mode === 'type') return winner(w)
  if (mode === 'native') return view.sim ? null : b.entries.filter((p) => p.label === gene).length / b.n
  if (mode === 'residual') return b.valid ? b.err / b.valid : null
  const frac = roles.includes(mode) || ['frc', 'fdc', 'bt'].includes(mode)
  if (frac) {
    const allowed = view.sim
      ? ['B', 'T', 'DC', ...subtypes, ...(view.organic ? ['Mac'] : [])]
      : view.pred?.keys || view.support || []
    const requested =
      mode === 'fdc'
        ? ['FDC']
        : mode === 'frc'
          ? ['FRC', ...subtypes]
          : mode === 'bt'
            ? ['B', 'T']
            : [mode]
    if (
      !requested.some((k) => allowed.includes(k)) ||
      (mode === 'bt' && !requested.every((k) => allowed.includes(k)))
    )
      return null
    if (b.n === (w.Unk || 0)) return null
  }
  if (mode === 'bt') {
    const n = (w.B || 0) + (w.T || 0)
    return n > 0 ? (w.B || 0) / n : null
  }
  if (mode === 'n') return b.n
  if (mode === 'frc') return ['FRC', ...subtypes].reduce((s, k) => s + (w[k] || 0), 0) / b.n
  if (mode === 'fdc') return (w.FDC || 0) / b.n
  if (mode === 'gene') {
    const k = upper(gene)
    let y = 0,
      n = 0
    for (const p of b.entries) {
      const value = view.sim ? ref[p.label]?.[k] : p.values[view.index[k]]
      p.expr = Number.isFinite(value) ? value : null
      if (Number.isFinite(value)) {
        y += value
        n++
      }
    }
    b.exprN = n
    return n ? y / n : null
  }
  if (mode === 'cx' || mode === 'cc' || mode === 'lt') {
    if (!view.sim) return null
    const vals = b.entries.filter((p) => p.node).map((p) => p.node[{ cx: 1, cc: 2, lt: 3 }[mode]] / 1e4)
    return vals.length ? vals.reduce((n, v) => n + v, 0) / vals.length : null
  }
  if (roles.includes(mode)) return (w[mode] || 0) / b.n
  return null
}
export function compute(view, pitch, mode, ref, gene) {
  const bins = grid(view.items, pitch, view.origin)
  const values = []
  for (const b of bins.values()) {
    b.value = measure(b, mode, view, ref, gene)
    if (Number.isFinite(b.value)) values.push(b.value)
  }
  values.sort((a, b) => a - b)
  const max =
    mode === 'n' || mode === 'gene' ? values[Math.floor(0.98 * values.length)] || values.at(-1) || 1 : 1
  return { view, pitch, bins, mode, gene, max }
}

// Count each undirected first-neighbor edge once. Do not interpolate empty bins.
export function sectionStats(view, bins) {
  const ratios = new Map()
  let B = 0,
    T = 0,
    unknown = 0,
    count = 0,
    total = 0
  for (const b of bins.values()) {
    B += b.counts.B || 0
    T += b.counts.T || 0
    unknown += b.counts.Unk || 0
    count += b.n
    const v = measure(b, 'bt', view)
    if (v != null) {
      ratios.set(b.key, v)
      total += v
    }
  }
  const n = ratios.size,
    avg = n ? total / n : null
  let variance = 0,
    products = 0,
    edges = 0
  for (const [key, v] of ratios) {
    const b = bins.get(key)
    variance += (v - avg) ** 2
    for (const [dx, dy] of [
      [1, 0],
      [0, 1],
      [-1, 1],
    ]) {
      const w = ratios.get(b.q + dx + ',' + (b.r + dy))
      if (w == null) continue
      edges++
      products += (v - avg) * (w - avg)
    }
  }
  return {
    basis: view.metric,
    observations: count,
    bins: bins.size,
    unclassified: unknown,
    eligible: n,
    pooledBT: n ? B / (B + T) : null,
    meanBT: avg,
    edges,
    moranI: edges && variance > 1e-12 ? (n * products) / (edges * variance) : null,
  }
}
