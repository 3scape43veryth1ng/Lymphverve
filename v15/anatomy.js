// Orthographic depth passes for the whole-node camera. Surface samples,
// vessel centerlines and reference voxels share the same 3D coordinate system.
import { solid, surface, radius2 } from './solid.js'
import { random, observed } from '../v14/model.js'
const inks = {
  afferent: '#54d3e4',
  efferent: '#46ddc3',
  medullary: '#41dbb3',
  cortical: '#50efc2',
  trabecular: '#64b5df',
  sinus: '#56d7bf',
  artery: '#ff5978',
  vein: '#4e9bff',
  capillary: '#bf96ef',
  HEV: '#eb9bff',
}
const rng = random(5081)
const shell = [],
  tissue = []
for (let j = 0; j < 21500; j++) {
  const v = 2 * rng() - 1,
    h = Math.sqrt(1 - v * v),
    a = rng() * Math.PI * 2
  const radius = j < 15000 ? 1 : 0.95 + 0.04 * rng()
  const xyz = surface(h * Math.cos(a) * radius, v * radius, h * Math.sin(a) * radius)
  shell.push([xyz, j < 15000, rng()])
}
for (const [i, p] of solid.xy.entries()) {
  for (let k = 0; k < 6; k++) {
    const point = p.map((x) => x + solid.pitch * (rng() - 0.5))
    if (radius2(...point) > 0.955 ** 2) continue
    tissue.push([point, i, rng(), rng()])
  }
}
function tube(c, pts, width, color, alpha) {
  if (pts.length < 2) return
  c.beginPath()
  c.moveTo(pts[0][0], pts[0][1])
  for (let i = 1; i < pts.length; i++) c.lineTo(pts[i][0], pts[i][1])
  c.lineJoin = c.lineCap = 'round'
  c.strokeStyle = color
  for (const [w, a] of [
    [1.8, 0.065],
    [1.28, 0.15],
    [1, 0.48],
    [0.67, 0.53],
  ]) {
    c.globalAlpha = alpha * a
    c.lineWidth = Math.max(0.4, w * width)
    c.stroke()
  }
  c.strokeStyle = '#f0faff'
  c.lineWidth = Math.max(0.45, width * 0.21)
  c.globalAlpha = 0.42 * alpha
  c.stroke()
  c.globalAlpha = 1
}
function callout(c, point, text, side, y, w, color) {
  const left = side === 0,
    x = left ? 22 : w - 22
  c.font = '500 11px Inter, sans-serif'
  const len = c.measureText(text).width
  const start = x + (left ? 1 : -1) * (len + 7)
  c.strokeStyle = color
  c.globalAlpha = 0.72
  c.lineWidth = 0.85
  c.beginPath()
  c.moveTo(start, y - 4)
  c.lineTo(0.56 * start + 0.44 * point[0], y - 4)
  c.lineTo(point[0], point[1])
  c.stroke()
  c.globalAlpha = 1
  c.fillStyle = color
  c.beginPath()
  c.arc(point[0], point[1], 2.15, 0, Math.PI * 2)
  c.fill()
  c.textAlign = left ? 'left' : 'right'
  c.fillStyle = '#071423e6'
  c.fillRect(x - (left ? 6 : len + 6), y - 16, len + 12, 22)
  c.fillStyle = '#cadaec'
  c.fillText(text, x, y)
  c.textAlign = 'left'
}
export function organLayers(c, o, project, scale, W, H, zoom, clip, field, colorFor) {
  const m = o.model,
    flags = o.flags
  const dense = m.active > 2000
  const skin = flags.capsule || flags.sinuses ? shell.map(([p]) => project(...p)) : []
  const pipes = m.domain.lines
    .filter((v) =>
      v.kind === 'HEV'
        ? flags.portals
        : ['artery', 'vein', 'capillary'].includes(v.kind)
          ? flags.blood
          : flags.sinuses,
    )
    .map((v) => ({ ...v, screen: v.p.map((p) => project(...p)) }))
  const active = solid.xy.map((p, i) =>
    project(
      p[0] + m.mesh.displacement[0][i],
      p[1] + m.mesh.displacement[1][i],
      p[2] + m.mesh.displacement[2][i],
    ),
  )
  function skinLayer(front) {
    for (let j = 0; j < skin.length; j++) {
      const [x, y, z] = skin[j],
        [, outer, a] = shell[j]
      if (z > clip || z > 0 !== front || !(outer ? flags.capsule : flags.sinuses)) continue
      c.fillStyle = outer ? '#a0dcff' : '#46e7d1'
      const edge = Math.exp(-Math.abs(z) / 440)
      c.globalAlpha = (outer ? (front ? 0.11 : 0.25) : 0.17) + 0.48 * edge
      const q = Math.min(4, Math.max(0.65, scale * (outer ? 10 + 19 * a : 16 + 29 * a)))
      c.fillRect(x - q / 2, y - q / 2, q, q)
    }
    c.globalAlpha = 1
  }
  function vessels(layer) {
    for (const v of pipes) {
      const external = ['afferent', 'efferent'].includes(v.kind)
      const alpha =
        v.kind === 'cortical'
          ? 0.5
          : v.kind === 'trabecular'
            ? 0.65
            : v.kind === 'sinus' || v.kind === 'medullary'
              ? 0.52
              : 1
      let path = []
      const flush = () => {
        tube(c, path, v.r * 2 * scale, inks[v.kind], alpha * (layer === 0 ? 0.74 : 1))
        path = []
      }
      for (let i = 1; i < v.screen.length; i++) {
        const a = v.screen[i - 1],
          b = v.screen[i]
        const z = (a[2] + b[2]) / 2
        if (z > clip || layer !== (external ? 3 : z < -330 ? 0 : z > 380 ? 2 : 1)) {
          if (path.length) flush()
          continue
        }
        if (!path.length) path.push(a)
        path.push(b)
      }
      flush()
    }
  }
  function mist(front) {
    if (!flags.texture && !field) return
    for (const [p, i, r, t] of tissue) {
      const [x, y, z] = project(...p)
      if (z > clip || z > 0 !== front) continue
      const b = m.free ? m.localB[i] : observed.B[i],
        u = m.free ? m.localT[i] : observed.T[i]
      const value = field?.[i]
      c.fillStyle = field ? colorFor(value) : r < b ? '#a488fe' : r < b + u ? '#37ddd7' : '#6994d3'
      c.globalAlpha = field ? 0.42 : dense ? 0.052 : front ? 0.16 : 0.27
      const size = Math.max(0.8, Math.min(9, scale * (16 + 34 * t)))
      c.fillRect(x, y, size, size)
    }
    c.globalAlpha = 1
  }
  function mesh(front) {
    if (!o.mesh) return
    for (let k = 0; k < 3; k++) {
      c.beginPath()
      for (let e = 0; e < solid.edges.length; e++) {
        if (!m.mesh.enabled[e] || Math.min(2, Math.floor(m.mesh.weight[e] * 3)) !== k) continue
        const [i, j] = solid.edges[e],
          a = active[i],
          b = active[j]
        if (a[2] + b[2] > 0 !== front || Math.max(a[2], b[2]) > clip) continue
        c.moveTo(a[0], a[1])
        c.lineTo(b[0], b[1])
      }
      c.lineWidth = 0.55 + k * 0.21
      c.strokeStyle = '#9bdcba'
      c.globalAlpha = (0.02 + k * 0.023) * (flags.texture ? 1 : 2.75)
      c.stroke()
    }
    c.globalAlpha = 1
  }
  function arrows() {
    if (!flags.arrows || !m.rate) return
    const f = m.mesh.fluid
    c.strokeStyle = '#c3ffff'
    c.lineWidth = 1
    c.beginPath()
    for (let e = 0; e < solid.edges.length; e++) {
      const d = (f.forward[e] - f.back[e]) * m.rate
      if (Math.abs(d) < 0.00017 || e % 4 !== 0) continue
      const [i, j] = solid.edges[e],
        a = active[d > 0 ? i : j],
        b = active[d > 0 ? j : i]
      if (Math.max(a[2], b[2]) > clip) continue
      const x = b[0] - a[0],
        y = b[1] - a[1],
        u = a[0] + 0.78 * x,
        v = a[1] + 0.78 * y
      c.moveTo(a[0], a[1])
      c.lineTo(u, v)
      c.lineTo(u - 0.24 * x + 0.14 * y, v - 0.24 * y - 0.14 * x)
      c.moveTo(u, v)
      c.lineTo(u - 0.24 * x - 0.14 * y, v - 0.24 * y + 0.14 * x)
    }
    c.globalAlpha = 0.8
    c.stroke()
    c.globalAlpha = 1
  }
  function labels() {
    if (!flags.labels || W < 490 || zoom > 1.55 || clip < 3400) return
    const label = (name, kind, side, py, n = 0, t = 0.5) => {
      const branch = pipes.filter((v) => v.kind === kind)[n]
      if (!branch) return
      const list = branch.screen
      callout(c, list[Math.floor(t * (list.length - 1))], name, side, H * py, W, inks[kind])
    }
    label('Afferent lymphatic', 'afferent', 0, 0.215, 1, 0.35)
    if (flags.capsule)
      callout(c, project(...surface(-0.99, -0.13, 0.05)), 'Capsule', 0, H * 0.395, W, '#aed4f1')
    if (flags.sinuses)
      callout(
        c,
        project(...surface(-0.82, 0.48, 0.17)),
        'Subcapsular sinus',
        0,
        H * 0.77,
        W,
        '#6be1cf',
      )
    label('Trabecular sinus', 'trabecular', 0, 0.6, 4, 0.25)
    label('Paracortical sinus', 'cortical', 1, 0.367, 5, 0.35)
    label('HEV', 'HEV', 1, 0.176, 4, 0.62)
    label('Medullary sinus', 'medullary', 1, 0.268, 0, 0.3)
    label('Artery', 'artery', 1, 0.67, 0, 0.22)
    label('Efferent lymphatic', 'efferent', 1, 0.778, 0, 0.75)
    label('Vein', 'vein', 1, 0.848, 0, 0.63)
  }
  return {
    back() {
      skinLayer(false)
      mist(false)
      mesh(false)
      vessels(0)
    },
    middle() {
      vessels(1)
      mist(true)
      mesh(true)
    },
    front() {
      vessels(2)
      skinLayer(true)
      vessels(3)
      arrows()
      labels()
      c.lineCap = 'butt'
    },
  }
}
