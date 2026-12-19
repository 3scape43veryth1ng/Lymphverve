import { deform } from '../mouse/flow.js'
import { random } from '../naive/tissue.js'
import { components } from './assay.js'
export const palette = [
  [82, 218, 205],
  [255, 176, 104],
  [177, 148, 253],
  [103, 167, 255],
  [250, 127, 165],
  [202, 222, 115],
]
const hues = ['#52dacd', '#ffb068', '#b194fd', '#67a7ff', '#fa7fa5', '#cade73']
const tau = Math.PI * 2
const dots = [],
  r = random(1257)
for (let i = 0; i < 9800; i++) {
  const a = r() * tau,
    z = 2 * r() - 1,
    q = Math.sqrt(1 - z * z)
  dots.push(deform(q * Math.cos(a), q * Math.sin(a), z))
}
const key = (x, y, z) => (x + 216) / 12 + ((y + 216) / 12) * 40 + ((z + 144) / 12) * 1600
const axes = [1, 40, 1600],
  offsets = [0, 1, 40, 41, 1600, 1601, 1640, 1641]
export function graph(g) {
  const index = new Map()
  const points = g.points.map(([x, y, z], id) => {
    const k = key(x, y, z)
    index.set(k, id)
    return { x, y, z, id, k, links: [] }
  })
  for (const p of points) {
    for (let a = -1; a <= 1; a++)
      for (let b = -1; b <= 1; b++)
        for (let c = -1; c <= 1; c++) {
          const d = a * a + b * b + c * c
          if (!d || d > 2) continue
          const j = index.get(p.k + a + 40 * b + 1600 * c)
          if (j !== undefined) p.links.push(j)
        }
  }
  return { points, index }
}
// Surface nets over sampled B fractions. Only the probe graph defines connectivity.
function surface(g, frame, cut) {
  const { points } = (g.graph ??= graph(g))
  for (const p of points) p.fraction = frame.probes[p.id] / 10000
  const raw = components(points, cut)
  const color = new Map(raw.large.map((q, i) => [q.id, i % palette.length]))
  const vals = new Float64Array(48000)
  for (const p of points) vals[p.k] = p.fraction
  const vertices = new Map(),
    faces = []
  function vertex(k) {
    if (vertices.has(k)) return vertices.get(k)
    let x = 0,
      y = 0,
      z = 0,
      n = 0
    for (let h = 0; h < 8; h++) {
      const a = k + offsets[h],
        v = vals[a]
      for (let j = 0; j < 3; j++) {
        if (h & (1 << j)) continue
        const w = vals[a + axes[j]]
        if (v >= cut === w >= cut) continue
        const t = (cut - v) / (w - v)
        x += (h & 1) + (j === 0 ? t : 0)
        y += ((h >> 1) & 1) + (j === 1 ? t : 0)
        z += (h >> 2) + (j === 2 ? t : 0)
        n++
      }
    }
    const p = [
      ((k % 40) - 18 + x / n) * 12,
      ((Math.floor(k / 40) % 40) - 18 + y / n) * 12,
      (Math.floor(k / 1600) - 12 + z / n) * 12,
    ]
    vertices.set(k, p)
    return p
  }
  for (const p of points) {
    const c = color.get(raw.map[p.id])
    if (c == null) continue
    for (let j = 0; j < 3; j++)
      for (const sign of [-1, 1]) {
        const d = axes[j]
        if (vals[p.k + sign * d] >= cut) continue
        const a = p.k + (sign < 0 ? -d : 0),
          b = axes[(j + 1) % 3],
          e = axes[(j + 2) % 3]
        faces.push({ p: [vertex(a), vertex(a - b), vertex(a - b - e), vertex(a - e)], c, sign })
      }
  }
  return { faces, raw, color, points, vertices: [...vertices.values()] }
}
const ball = (c, x, y, r, col) => {
  c.fillStyle = col
  c.beginPath()
  c.arc(x, y, r, 0, tau)
  c.fill()
}
function line(c, a, b, col, w = 1) {
  c.beginPath()
  c.strokeStyle = col
  c.lineWidth = w
  c.moveTo(...a.slice(0, 2))
  c.lineTo(...b.slice(0, 2))
  c.stroke()
}
function badge(ctx, x, y, num, col) {
  ball(ctx, x, y, 11, '#0a1625eb')
  ctx.strokeStyle = col
  ctx.lineWidth = 1.4
  ctx.stroke()
  ctx.fillStyle = 'white'
  ctx.textAlign = 'center'
  ctx.font = '500 11px Plex'
  ctx.fillText(num, x, y + 4)
}
export function draw(el, d, i, state) {
  if (!d?.frames[i]) return
  const { geometry: g } = d,
    f = d.frames[i],
    W = el.clientWidth,
    H = el.clientHeight
  if (!W || !H) return
  const k = Math.min(2, devicePixelRatio),
    ctx = el.getContext('2d')
  if (el.width !== Math.round(W * k) || el.height !== Math.round(H * k)) {
    el.width = W * k
    el.height = H * k
  }
  ctx.setTransform(k, 0, 0, k, 0, 0)
  ctx.clearRect(0, 0, W, H)
  const { yaw, pitch, zoom, mode, rule, net, clip } = state
  const threshold = [0.65, 0.7, 0.75][rule]
  const scale = (zoom * Math.min(W / 800, H / 625)) / g.s
  const ca = Math.cos(yaw),
    sa = Math.sin(yaw),
    cb = Math.cos(pitch),
    sb = Math.sin(pitch)
  const project = ([x, y, z]) => {
    const X = ca * y + sa * z,
      Z = ca * z - sa * y,
      Y = cb * x - sb * Z,
      D = cb * Z + sb * x
    return [
      W * 0.5 + scale * (X * 0.966 - Y * 0.259),
      H * 0.5 + scale * (Y * 0.966 + X * 0.259),
      D / (g.s * 275),
    ]
  }
  if (el.f !== f || el.rule !== rule) {
    el.mesh = surface(g, f, threshold)
    el.f = f
    el.rule = rule
  }
  const { faces, vertices, raw, color, points } = el.mesh
  el.hits = []
  ctx.fillStyle = '#7ab9ce33'
  for (const q of dots) {
    const [x, y, z] = project([q[0] * g.s, q[1] * g.s, q[2] * g.s])
    if (z <= clip) ctx.fillRect(x, y, 1.1, 1.1)
  }
  const nodes = g.frc.map((j) => project(g.sites[j]))
  const wires = () => {
    for (const [a, b] of g.edges)
      if (nodes[a][2] <= clip && nodes[b][2] <= clip)
        line(ctx, nodes[a], nodes[b], mode === 2 ? '#77b6d15e' : '#79b9d52d', 0.83)
  }
  if (net || mode === 2) wires()
  if (mode === 0) {
    for (const p of vertices) p.screen = project(p)
    const onscreen = []
    for (const a of faces) {
      const q = a.p.map((x) => x.screen)
      const z = (q[0][2] + q[1][2] + q[2][2] + q[3][2]) * 0.25
      if (z > clip) continue
      const dx = q[2][0] - q[0][0],
        dy = q[2][1] - q[0][1],
        dz = (q[2][2] - q[0][2]) * g.s * 275 * scale
      const ex = q[3][0] - q[1][0],
        ey = q[3][1] - q[1][1],
        ez = (q[3][2] - q[1][2]) * g.s * 275 * scale
      const v = (dx * ey - dy * ex) * a.sign
      // Projection swaps x and y.
      if (v > 0 && clip >= 1) continue
      const u = (dy * ez - dz * ey) * a.sign,
        w = (dz * ex - dx * ez) * a.sign
      const L = Math.hypot(u, w, v) + 0.00001,
        shade = 0.47 + 0.55 * Math.max(0, (0.3 * u + 0.46 * w - 0.84 * v) / L) + 0.13 * z
      const rgb = palette[a.c].map((c) => Math.min(255, Math.round(c * shade + 6)))
      onscreen.push({ z, q, fill: 'rgb(' + rgb.join(',') + ')' })
    }
    onscreen.sort((a, b) => a.z - b.z)
    ctx.lineJoin = 'round'
    for (const { q, fill } of onscreen) {
      ctx.beginPath()
      ctx.moveTo(q[0][0], q[0][1])
      for (let j = 1; j <= 3; j++) ctx.lineTo(q[j][0], q[j][1])
      ctx.closePath()
      ctx.fillStyle = fill
      ctx.strokeStyle = fill
      ctx.lineWidth = 1
      ctx.fill()
      ctx.stroke()
    }
  }
  if (mode === 1) {
    const pts = []
    for (let j = 0; j < f.cells.length; j++) {
      const u = +f.cells[j]
      if (!u) continue
      const q = project(g.sites[j])
      if (q[2] <= clip) pts.push([...q, u])
    }
    pts.sort((a, b) => a[2] - b[2])
    for (const [x, y, z, t] of pts) {
      ctx.globalAlpha = Math.min(0.93, Math.max(0.11, 0.52 + 0.48 * z)) * (t === 2 ? 1 : 0.62)
      ball(ctx, x, y, Math.max(0.8, scale * 2.52), t === 2 ? '#ae9dfc' : '#45e2c8')
    }
    ctx.globalAlpha = 1
  }
  if (mode === 3 || mode === 0) {
    const pp = points.map((p) => project([p.x, p.y, p.z]))
    for (const p of points) {
      const q = pp[p.id]
      if (q[2] > clip) continue
      el.hits.push([
        q,
        'B 비율 ' +
          (p.fraction === 0 ? '산정 제외' : (p.fraction * 100).toFixed(1) + '%') +
          ' · ' +
          g.points[p.id].join(', ') +
          ' µm',
      ])
      const col = hues[color.get(raw.map[p.id])]
      if (mode === 3 && col)
        for (const j of p.links)
          if (j > p.id && raw.map[j] === raw.map[p.id] && pp[j][2] <= clip)
            line(ctx, q, pp[j], col + '64', 0.93)
      if (mode === 3)
        ball(
          ctx,
          q[0],
          q[1],
          col ? 3.2 : 1.2,
          col || (p.fraction >= threshold ? '#aec6db' : '#8b99b84f'),
        )
      else if (col) ball(ctx, q[0], q[1], 0.95, '#fbffff58')
    }
    if (state.labels)
      for (const [j, a] of raw.large.entries()) {
        const [x, y, z] = project([a.x, a.y, a.z])
        if (z <= clip) badge(ctx, x, y, j + 1, hues[j % 6])
      }
  }
  if (net || mode === 2)
    for (const [j, q] of nodes.entries()) {
      if (q[2] > clip) continue
      const [fdc, cx, cc, lt] = f.nodes[j].map((v) => v / 10000)
      const col = fdc >= 0.5 ? '#ffd480' : cx > cc ? '#cc98fd' : '#78d5e9'
      if (mode === 2) {
        ball(ctx, q[0], q[1], 7, col + '36')
        el.hits.push([
          q,
          'FRC ' +
            j +
            '  ·  FDC ' +
            fdc.toFixed(2) +
            '  ·  CXCL13 ' +
            cx.toFixed(2) +
            '  ·  CCL ' +
            cc.toFixed(2) +
            '  ·  LT ' +
            lt.toFixed(2),
        ])
      }
      ball(ctx, q[0], q[1], mode === 2 ? 3.7 : 1.8, col + (mode === 2 ? '' : '9e'))
    }
  const length = scale * 40
  line(ctx, [21, H - 23], [21 + length, H - 23], '#d5e3eb', 2)
  ctx.fillStyle = '#b5c6d5'
  ctx.textAlign = 'left'
  ctx.font = '11px Plex'
  ctx.fillText('40 µm', 21, H - 31)
}
