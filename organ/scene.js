import { grid8 as g, colors8, deform, inner, clamp } from './anatomy.js'
import { Random } from '../mouse/simulation.js'
const pigment = {
  in: '#54d9d6',
  out: '#45ebbf',
  sinus: '#58d7bb',
  vein: '#619ffb',
  artery: '#fa6486',
  hev: '#d78aff',
  capillary: '#d08eba',
}
const ramp = [
  '#3d5689',
  '#4674c9',
  '#3da4e3',
  '#21c6d4',
  '#49e3b5',
  '#b5eb84',
  '#ffdc6a',
  '#ff9a50',
  '#ff6266',
]
const TAU = 2 * Math.PI
const color = (c, a) =>
  c +
  Math.max(0, Math.min(255, Math.round(a * 255)))
    .toString(16)
    .padStart(2, '0')
function disc(c, x, y, r, ink) {
  c.fillStyle = ink
  c.beginPath()
  c.arc(x, y, r, 0, TAU)
  c.fill()
}
function bead(ink) {
  const el = document.createElement('canvas')
  el.width = el.height = 44
  const c = el.getContext('2d')
  const glow = c.createRadialGradient(22, 22, 1, 22, 22, 22)
  glow.addColorStop(0, color(ink, 0.5))
  glow.addColorStop(0.55, color(ink, 0.18))
  glow.addColorStop(1, color(ink, 0))
  c.fillStyle = glow
  c.fillRect(0, 0, 44, 44)
  const f = c.createRadialGradient(19, 18, 0, 22, 22, 10)
  f.addColorStop(0, '#ecfbff')
  f.addColorStop(0.26, ink)
  f.addColorStop(0.74, color(ink, 0.78))
  f.addColorStop(1, color(ink, 0.28))
  disc(c, 22, 22, 10, f)
  disc(c, 19, 18, 1.7, '#f5feffcb')
  return el
}
const dots = [...colors8, ...ramp].map(bead)
const shell = []
const r = new Random(733)
for (let j = 0; j < 12800; j++) {
  const theta = TAU * r.next(),
    v = 2 * r.next() - 1,
    b = Math.sqrt(1 - v * v),
    u = b * Math.cos(theta),
    w = b * Math.sin(theta)
  const t = j < 8000 ? 1 : inner + 0.097 * r.next()
  shell.push([...deform(u * t, v * t, w * t), j < 8000 ? 1 : 0])
}
function path(c, p) {
  c.beginPath()
  for (const t of p) c.lineTo(t[0], t[1])
}
function stroke(c, ink, w) {
  c.strokeStyle = ink
  c.lineWidth = w
  c.stroke()
}
function vessel(c, v, pts, k, a) {
  const ink = pigment[v.kind],
    outer = ['in', 'out'].includes(v.kind),
    w = Math.max(0.92, 1.64 * v.r * k)
  c.lineCap = 'round'
  c.lineJoin = 'round'
  path(c, pts)
  for (const [t, alpha] of [
    [1.45, 0.055],
    [1.13, 0.095],
    [1, 0.18],
    [0.8, 0.19],
    [0.58, 0.28],
    [0.3, 0.25],
  ])
    stroke(c, color(ink, a * alpha), Math.max(0.8, t * w))
  stroke(c, color('#dbffff', a * (outer ? 0.21 : 0.26)), Math.max(0.45, w * 0.105))
  if (outer || v.kind === 'hev') {
    for (let n = 0; n < pts.length - 1; n++)
      for (let t = 0; t < 3; t++) {
        const q = pts[n],
          u = pts[n + 1],
          s = 0.5 + 0.42 * Math.sin(n * 31 + t * 4)
        disc(
          c,
          q[0] + (u[0] - q[0]) * s + w * 0.24 * Math.cos(n * 43 + t),
          q[1] + (u[1] - q[1]) * s + w * 0.26 * Math.sin(n * 32 + t * 1.8),
          0.56 + 0.42 * Math.cos(n + t),
          color('#d9fff8', a * 0.68),
        )
      }
  }
}
function legend(c, point, x, y, text, side, col = '#9eafc5') {
  c.font = '12px Inter, "Noto Sans CJK KR", sans-serif'
  const len = c.measureText(text).width
  c.textAlign = side < 0 ? 'left' : 'right'
  const b = x + side * -1 * (len + 8)
  c.beginPath()
  c.moveTo(b, y - 4)
  c.lineTo((b + point[0]) / 2, y - 4)
  c.lineTo(point[0], point[1])
  stroke(c, color(col, 0.7), 0.86)
  disc(c, point[0], point[1], 2.2, col)
  c.fillStyle = '#071422dd'
  c.fillRect(x - (side < 0 ? 6 : len + 6), y - 16, len + 12, 23)
  c.fillStyle = '#c3d8ed'
  c.fillText(text, x, y)
}
export class Scene {
  constructor(el, pick) {
    this.el = el
    this.c = el.getContext('2d')
    this.visible = [true, true, true, true, true]
    this.flags = {
      shell: true,
      sinus: true,
      blood: true,
      frc: false,
      flow: false,
      labels: true,
      track: false,
    }
    this.mode = 'cell'
    this.focus = 0
    this.trail = []
    this.old = []
    this.hits = []
    this.cut = 1
    this.reset()
    let start
    el.onpointerdown = (e) => {
      el.setPointerCapture(e.pointerId)
      start = [e.offsetX, e.offsetY, this.yaw, this.tilt, this.panX, this.panY, e.shiftKey]
    }
    el.onpointermove = (e) => {
      if (!start) return
      const dx = e.offsetX - start[0],
        dy = e.offsetY - start[1]
      if (start[6]) {
        this.panX = start[4] + dx
        this.panY = start[5] + dy
      } else {
        this.yaw = start[2] + dx * 0.009
        this.tilt = clamp(start[3] + dy * 0.008, -1.5, 1.5)
      }
      this.paint()
    }
    el.onpointerup = (e) => {
      if (start && Math.hypot(start[0] - e.offsetX, start[1] - e.offsetY) < 4) {
        let d = 16,
          h = null
        for (const [x, y, id] of this.hits) {
          const r = Math.hypot(x - e.offsetX, y - e.offsetY)
          if (r < d) {
            h = id
            d = r
          }
        }
        if (h != null) pick(h)
      }
      start = null
    }
    el.onpointercancel = () => (start = null)
    el.onwheel = (e) => {
      e.preventDefault()
      this.zoomBy(Math.exp(-0.001 * e.deltaY))
    }
  }
  reset() {
    this.yaw = -0.13
    this.tilt = 0.16
    this.zoom = 1
    this.panX = this.panY = 0
    this.paint()
  }
  zoomBy(s) {
    this.zoom = clamp(this.zoom * s, 0.52, 4.5)
    this.paint()
  }
  update(frame) {
    this.previous = this.frame?.traces
    this.frame = frame
    if (this.focus && this.flags.track) {
      const c = frame.rows.find((v) => v[0] === this.focus)
      if (c) {
        this.trail.push(c.slice(2, 5).map((v) => v / frame.scale))
        if (this.trail.length > 230) this.trail.shift()
      }
    }
    this.paint()
  }
  paint() {
    const f = this.frame,
      el = this.el,
      w = el.clientWidth,
      h = el.clientHeight
    if (!f || !w || !h) return
    const dpr = Math.min(2, devicePixelRatio || 1),
      c = this.c
    if (el.width !== Math.round(w * dpr) || el.height !== Math.round(h * dpr)) {
      el.width = Math.round(w * dpr)
      el.height = Math.round(h * dpr)
    }
    c.setTransform(dpr, 0, 0, dpr, 0, 0)
    c.clearRect(0, 0, w, h)
    c.save()
    const flags = this.flags,
      s = f.scale,
      a = Math.cos(this.yaw),
      b = Math.sin(this.yaw),
      u = Math.cos(this.tilt),
      v = Math.sin(this.tilt)
    const zoom = (Math.min(w / 878, (h - 80) / 726) * this.zoom * s) / (f.cfg.length / 700)
    const cx = w * 0.489 + this.panX,
      cy = h * 0.509 + this.panY
    const project = (x, y, z) => {
      const X = x * a + z * b,
        Z = z * a - x * b,
        Y = u * y - v * Z
      return [
        cx + zoom * (0.907 * X - 0.421 * Y),
        cy + zoom * (0.421 * X + 0.907 * Y),
        u * Z + v * y,
      ]
    }
    const P = (p) => project(...p),
      clip = this.cut * 365
    const skin = flags.shell || flags.sinus ? shell.map((p) => P(p)) : []
    const nodes = f.net.map((p) => project(p[0] / s, p[1] / s, p[2] / s))
    const tree = f.sprouts?.length ? g.lines.concat(f.sprouts) : g.lines
    const pipes = tree.map((l) => l.p.map(P))
    const shellLayer = (front) => {
      c.fillStyle = front ? '#90caec' : '#69b2d0'
      for (let j = 0; j < skin.length; j++) {
        const p = skin[j],
          outer = shell[j][3]
        if (p[2] > 0 !== front || p[2] > clip || !(outer ? flags.shell : flags.sinus)) continue
        c.globalAlpha = outer
          ? (front ? 0.21 : 0.28) + 0.33 * Math.exp(-Math.abs(p[2]) / 40)
          : 0.115
        const size = clamp(zoom * (outer ? 1.7 : 2.55), 0.8, 2.9)
        c.fillRect(p[0], p[1], size, size)
      }
      c.globalAlpha = 1
    }
    const lines = (layer) => {
      for (let j = 0; j < tree.length; j++) {
        const line =
            f.diameters && j < g.lines.length
              ? { ...tree[j], r: tree[j].r * f.diameters[j] }
              : tree[j],
          blood = !['in', 'out', 'sinus'].includes(line.kind)
        if (!(blood ? flags.blood : flags.sinus)) continue
        const path0 = pipes[j],
          isExternal = ['in', 'out'].includes(line.kind)
        const level = this.mode === 'anatomy' ? 1.15 : 1
        let pts = []
        const flush = () => {
          if (pts.length > 1)
            vessel(
              c,
              line,
              pts,
              zoom,
              (isExternal ? 1 : line.kind === 'sinus' ? 0.62 : line.kind === 'hev' ? 1.3 : 0.99) *
                level,
            )
          pts = []
        }
        for (let j = 0; j < path0.length - 1; j++) {
          const z = (path0[j][2] + path0[j + 1][2]) / 2
          const order = isExternal ? 3 : z < -38 ? 0 : z < 45 ? 1 : 2
          if (order === layer && z <= clip) {
            if (!pts.length) pts.push(path0[j])
            pts.push(path0[j + 1])
          } else flush()
        }
        flush()
      }
    }
    shellLayer(false)
    const cells = []
    for (const q of f.rows) {
      if (!this.visible[q[1]]) continue
      const p = project(q[2] / s, q[3] / s, q[4] / s)
      if (p[2] > clip) continue
      cells.push([p, q])
    }
    cells.sort((a, b) => a[0][2] - b[0][2])
    this.hits = []
    let seen = null,
      cursor = 0
    const field =
      this.mode === 'signal'
        ? f.signalField
        : this.mode === 'flow'
          ? f.fields[1]
          : this.mode === 'cx'
            ? f.fields[2]
            : null
    let max = 0.001
    if (field) {
      for (const row of f.rows) max = Math.max(max, field[row[5]])
    }
    const drawCells = (z) => {
      while (cursor < cells.length && cells[cursor][0][2] < z) {
        const [p, q] = cells[cursor++],
          fg = clamp(0.55 + p[2] * 0.002)
        const v = field
          ? field[q[5]] / max
          : this.mode === 'erk'
            ? q[8]
            : this.mode === 'stress'
              ? q[1] === 4
                ? clamp(q[15] * 6)
                : 0
              : null
        const img = dots[v === null ? q[1] : 5 + Math.round(8 * Math.sqrt(clamp(v)))]
        const r = clamp(((zoom * q[6]) / s) * (0.285 + 0.132 * fg), 1.08, 20)
        const opacity =
          this.mode === 'anatomy'
            ? 0.082
            : this.mode === 'stress' && q[1] !== 4
              ? 0.06
              : flags.frc && q[1] !== 4
                ? 0.42
                : 1
        c.globalAlpha = opacity * (0.18 + 0.52 * fg)
        c.drawImage(img, p[0] - 2.2 * r, p[1] - 2.2 * r, 4.4 * r, 4.4 * r)
        if (q[0] === this.focus) seen = [p, r]
        this.hits.push([p[0], p[1], q[0]])
      }
      c.globalAlpha = 1
    }
    const strands = (front) => {
      if (!flags.frc && this.mode !== 'stress') return
      for (const [i, j, strain, force] of f.links) {
        const x = nodes[i],
          y = nodes[j]
        if (x[2] + y[2] > 0 !== front || Math.max(x[2], y[2]) > clip) continue
        path(c, [x, y])
        stroke(
          c,
          color(
            this.mode === 'stress' ? ramp[clamp(Math.round(46 * force), 0, 8)] : '#b3e999',
            front ? 0.62 : 0.31,
          ),
          clamp(zoom * (1.15 + force * 5), 0.65, 3.5),
        )
      }
      for (const p of nodes)
        if (p[2] > 0 === front && p[2] <= clip)
          disc(c, p[0], p[1], clamp(3 * zoom, 1.6, 6), '#c4f4aab9')
    }
    lines(0)
    drawCells(-60)
    strands(false)
    drawCells(36)
    lines(1)
    drawCells(113)
    lines(2)
    drawCells(1000)
    strands(true)
    if (flags.lec && f.lec) {
      for (const [i, prox, density, diameter] of f.lec) {
        const p = P(g.pos[i])
        if (p[2] > clip) continue
        disc(
          c,
          p[0],
          p[1],
          clamp(zoom * diameter * 4, 1.3, 7),
          color(prox > 0.93 ? '#6bffae' : '#ffb476', clamp((0.45 + p[2] * 0.001) * density)),
        )
      }
    }
    shellLayer(true)
    lines(3)
    if (flags.flow || this.mode === 'flow') {
      for (let j = 0; j < f.traces.length; j++) {
        const pt = f.traces[j],
          p = P(pt)
        if (p[2] > clip) continue
        const i = g.at(...pt),
          sign = p[2] > 0 ? 1 : 0.7
        const speed = f.fields[1][i]
        const dt = clamp((9 * s) / (speed + 0.02), 0.9, 70)
        const t = project(
          pt[0] - (dt * f.fields[7][i]) / s,
          pt[1] - (dt * f.fields[8][i]) / s,
          pt[2] - (dt * f.fields[9][i]) / s,
        )
        path(c, [t, p])
        stroke(c, color('#9fedff', sign * 0.8), 1.2)
        disc(c, p[0], p[1], 1.65, '#f7fdfb')
      }
    }
    if (flags.track && this.trail.length > 1) {
      path(c, this.trail.map(P))
      stroke(c, '#ffdf85', 1.8)
    }
    if (seen) {
      const [p, r] = seen
      for (const [dr, col, w0] of [
        [7, '#61fbe380', 1],
        [3, '#ffffff', 1.9],
      ]) {
        c.beginPath()
        c.arc(p[0], p[1], r + dr, 0, TAU)
        stroke(c, col, w0)
      }
    }
    if (flags.labels && this.zoom < 1.65 && w > 465) {
      if (flags.shell)
        legend(
          c,
          P(deform(-0.76, -0.63, 0.16)),
          22,
          Math.max(this.mode === 'cell' || this.mode === 'anatomy' ? 131 : 151, h * 0.193),
          'Capsule',
          -1,
        )
      if (flags.sinus) {
        legend(c, P(deform(0.26, -0.9, 0.2)), w - 20, h * 0.224, 'Subcapsular sinus', 1)
        legend(c, pipes[0][6], 20, h * 0.465, 'Afferent lymphatic', -1, '#5ddbd7')
        legend(c, pipes[1][17], w - 19, h * 0.9, 'Efferent lymphatic', 1, '#71e5cb')
      }
      if (flags.blood) {
        const j = g.lines.findIndex((q) => q.kind === 'hev')
        legend(c, pipes[j][14], 22, h * 0.796, 'HEV', -1, '#dcb2ff')
        legend(c, pipes[2][10], w - 20, h * 0.34, 'Artery', 1, '#ff8195')
        legend(c, pipes[3][18], w - 17, h * 0.81, 'Vein', 1, '#81b2ff')
      }
    }
    c.globalAlpha = 1
    const target = (clamp(w * 0.16, 40, 110) * s) / zoom,
      bar = [500, 200, 100, 50, 20, 10, 5, 2, 1].find((x) => x <= target) || 1
    const bw = (bar * zoom) / s
    c.textAlign = 'left'
    c.fillStyle = '#aec7da'
    c.font = '11px Plex,monospace'
    c.fillText(bar + ' µm', 19, h - 31)
    path(c, [
      [19, h - 24],
      [19, h - 20],
      [19 + bw, h - 20],
      [19 + bw, h - 24],
    ])
    stroke(c, '#acc8dc', 1.2)
    c.save()
    c.translate(w - 46, h - 42)
    const ax = [
      [1, 0, 0],
      [0, 1, 0],
      [0, 0, 1],
    ]
    ax.forEach((q, i) => {
      const t = P(q),
        X = (26 * (t[0] - cx)) / zoom,
        Y = (26 * (t[1] - cy)) / zoom
      path(c, [
        [0, 0],
        [X, Y],
      ])
      stroke(c, ['#ff7693', '#6de7be', '#729eff'][i], 1.5)
      c.fillText('XYZ'[i], X + 2, Y + 3)
    })
    c.restore()
    c.restore()
  }
}
