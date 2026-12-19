import { deform, clamp } from '../mouse/flow.js'
import { random } from './tissue.js'
export const colors = ['#54dfd6', '#b191ff', '#ffb16e', '#91d78b']
export const fateColors = [
  '#536784',
  '#ffe29b',
  '#61eced',
  '#4e93ff',
  '#dc9cff',
  '#ff89a3',
  '#ffa658',
  '#94d382',
  '#617186',
]
const rgb = (hex, a) =>
  hex +
  Math.round(255 * clamp(a))
    .toString(16)
    .padStart(2, '0')
const tau = 2 * Math.PI
const ball = (ctx, x, y, r, color) => {
  ctx.beginPath()
  ctx.arc(x, y, r, 0, tau)
  ctx.fillStyle = color
  ctx.fill()
}
const sprites = {}
function sprite(col) {
  if (sprites[col]) return sprites[col]
  const el = document.createElement('canvas')
  el.width = el.height = 44
  const c = el.getContext('2d'),
    bg = c.createRadialGradient(22, 22, 3, 22, 22, 22)
  bg.addColorStop(0, rgb(col, 0.53))
  bg.addColorStop(1, rgb(col, 0))
  ball(c, 22, 22, 22, bg)
  const g = c.createRadialGradient(17, 16, 2, 22, 22, 13)
  g.addColorStop(0, '#efffff')
  g.addColorStop(0.42, col)
  g.addColorStop(0.94, rgb(col, 0.49))
  g.addColorStop(1, col)
  ball(c, 22, 22, 13, g)
  sprites[col] = el
  return el
}
const ramp = [
  '#33445d',
  '#3864aa',
  '#4d85cd',
  '#4aa8cc',
  '#52d7c8',
  '#a5e3a3',
  '#ffdd77',
  '#ff9d53',
  '#ff6652',
]
export class Scene {
  constructor(canvas, select) {
    this.canvas = canvas
    this.ctx = canvas.getContext('2d')
    this.mode = 0
    this.net = true
    this.flow = false
    this.cut = 100
    this.showPath = false
    this.region = true
    this.trail = []
    this.reset()
    const r = random(56781)
    this.shell = Array.from({ length: 8400 }, () => {
      const a = r() * tau,
        z = r() * 2 - 1,
        q = Math.sqrt(1 - z * z)
      return deform(Math.cos(a) * q, Math.sin(a) * q, z)
    })
    let drag
    canvas.onpointerdown = (e) => {
      canvas.setPointerCapture(e.pointerId)
      drag = [e.clientX, e.clientY, this.yaw, this.pitch, this.cx, this.cy]
    }
    canvas.onpointermove = (e) => {
      if (!drag) return
      const x = e.clientX - drag[0],
        y = e.clientY - drag[1]
      if (e.shiftKey) {
        this.cx = drag[4] + x
        this.cy = drag[5] + y
      } else {
        this.yaw = drag[2] + x * 0.009
        this.pitch = drag[3] + y * 0.009
      }
      this.draw()
    }
    canvas.onpointerup = (e) => {
      if (drag && this.hits && Math.hypot(e.clientX - drag[0], e.clientY - drag[1]) < 5) {
        let found = -1,
          near = 150
        for (const [x, y, id] of this.hits) {
          const d = (x - e.offsetX) ** 2 + (y - e.offsetY) ** 2
          if (d < near) {
            near = d
            found = id
          }
        }
        select(found)
      }
      drag = null
    }
    canvas.onpointercancel = () => (drag = null)
    canvas.onwheel = (e) => {
      e.preventDefault()
      this.magnify(Math.exp(-e.deltaY * 0.0012))
    }
    new ResizeObserver(() => this.draw()).observe(canvas)
  }
  reset() {
    this.yaw = -0.28
    this.pitch = 0.27
    this.roll = 0.57
    this.zoom = 1
    this.cx = this.cy = 0
    this.draw()
  }
  magnify(f) {
    this.zoom = clamp(this.zoom * f, 0.5, 5)
    this.draw()
  }
  draw() {
    const { canvas, ctx: c, frame: F, geometry: G, mode } = this
    if (!G || !F) return
    const W = canvas.clientWidth,
      H = canvas.clientHeight,
      dpr = Math.min(2, window.devicePixelRatio)
    if (!W || !H) return
    if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)) {
      canvas.width = W * dpr
      canvas.height = H * dpr
    }
    c.setTransform(dpr, 0, 0, dpr, 0, 0)
    c.clearRect(0, 0, W, H)
    c.fillStyle = '#667fa724'
    for (let x = 10; x < W; x += 21) for (let y = 10; y < H; y += 21) c.fillRect(x, y, 1, 1)
    const ca = Math.cos(this.yaw),
      sa = Math.sin(this.yaw),
      cb = Math.cos(this.pitch),
      sb = Math.sin(this.pitch),
      cr = Math.cos(this.roll),
      sr = Math.sin(this.roll)
    const S = (this.zoom * Math.min(W / 692, (H - 98) / 670)) / G.s
    const proj = (x, y, z) => {
      const u = ca * x + sa * z,
        w = ca * z - sa * x,
        v = cb * y - sb * w,
        d = cb * w + sb * y
      return [
        W * 0.52 + this.cx + (cr * u - sr * v) * S,
        H * 0.5 + this.cy + (sr * u + cr * v) * S,
        d / (G.s * 275),
      ]
    }
    const line = (a, b, col, width = 1) => {
      c.strokeStyle = col
      c.lineWidth = width
      c.beginPath()
      c.moveTo(a[0], a[1])
      c.lineTo(b[0], b[1])
      c.stroke()
    }
    const cut = this.cut === 100 ? 2 : this.cut / 100
    c.fillStyle = '#789dc429'
    for (const [x, y, z] of this.shell) {
      const [u, v, d] = proj(x * G.s, y * G.s, z * G.s)
      if (d <= cut) c.fillRect(u, v, 1.25, 1.25)
    }
    const project = G.sites.map((q) => proj(q[0], q[1], q[2]))
    if (this.net || mode === 1) {
      for (const [a, b, pipe] of G.edges) {
        const p = project[a],
          q = project[b]
        if (p[2] > cut || q[2] > cut) continue
        line(
          p,
          q,
          mode === 1 ? (pipe ? '#86f3d29a' : '#9ebfb950') : '#8caac542',
          mode === 1 && pipe ? 1.6 : 0.85,
        )
      }
    }
    if (this.flow) {
      for (let i = 0; i < project.length; i += 24) {
        const q = project[i],
          p = G.sites[i]
        if (q[2] > cut) continue
        const m = 7 / (0.001 + Math.hypot(p[3], p[4], p[5]))
        const b = proj(p[0] + m * p[3], p[1] + m * p[4], p[2] + m * p[5])
        line(q, b, '#83c9ff85', 1.1)
        ball(c, b[0], b[1], 1.4, '#83dfff')
      }
    }
    const nodes = new Map(F.display.map((v) => [v[0], v]))
    const hits = (this.hits = [])
    const ordered = []
    for (let u = 0; u < F.points.length; u += 4) {
      const j = F.points[u]
      if (j < 0) continue
      const [x, y, z] = project[j]
      if (z > cut) continue
      const t = F.points[u + 1],
        stage = F.points[u + 2],
        id = u / 4
      let col = colors[t],
        a = 0.3 + (0.45 * (z + 0.8)) / 1.6,
        size = t < 2 ? 1 : t === 2 ? 1.35 : 1.4
      if (mode === 1) {
        if (t !== 3) {
          a = 0.043
          size = 0.7
        } else {
          const f = nodes.get(j)
          col = f[1] >= 0.5 ? '#dca1ff' : f[4] > 0.4 ? '#ffbf76' : f[5] > f[6] ? '#64e3d6' : '#8dbdec'
          size = 2
          a = 0.96
        }
      }
      if (mode === 2 || mode === 3) {
        const val = F.fields[j * 4 + (mode === 2 ? 0 : 2)]
        const ratio = mode === 2 ? Math.min(1, val) : val / (val + 0.07)
        col = ramp[Math.round(8 * ratio)]
        a = 0.08 + 0.77 * ratio
        size = 0.88 + ratio * 0.6
      }
      if (mode === 4) {
        col = fateColors[stage]
        if (stage === 0 || stage === 7 || stage === 8) {
          a = 0.06
          size = 0.72
        } else {
          a = stage === 6 ? 0.32 : 0.99
          size = stage === 6 ? 1.2 : 2
        }
      }
      if (mode === 0 && t === 3) a = 0.95
      if (F.points[u + 3] >= 0 && (mode === 0 || mode === 4)) {
        size = 1.8
        a = 1
      }
      ordered.push([id, x, y, z, col, clamp(a), size])
    }
    ordered.sort((a, b) => a[3] - b[3])
    const sz = Math.max(4, Math.min(25, 4.16 * S))
    for (const [id, x, y, z, col, alpha, f] of ordered) {
      const radius = sz * f
      c.globalAlpha = alpha
      c.drawImage(sprite(col), x - radius, y - radius, radius * 2, radius * 2)
      if (alpha > 0.09) hits.push([x, y, id])
    }
    c.globalAlpha = 1
    for (const [id, x, y] of ordered) {
      const other = F.points[4 * id + 3]
      if (other >= 0 && other > id && mode !== 1) {
        const p = project[F.points[4 * other]]
        if (p[2] <= cut) line([x, y], p, '#ffdf80', 2.5)
      }
    }
    if (this.region)
      for (const o of F.regions) {
        const p = proj(o.x, o.y, o.z),
          r = S * o.R
        if (p[2] > cut) continue
        c.setLineDash(o.streak >= 4 ? [] : [5, 6])
        c.lineWidth = 1.65
        c.strokeStyle = o.streak >= 4 ? '#ffe69d' : '#b9adf7'
        c.beginPath()
        c.arc(p[0], p[1], r, 0, tau)
        c.stroke()
        c.setLineDash([])
        c.font = '12px Plex'
        c.fillStyle = c.strokeStyle
        c.fillText(Math.round(o.inFraction * 100) + '% B', p[0] - 20, p[1] - r - 6)
      }
    if (this.showPath)
      for (let i = 1; i < this.trail.length; i++)
        line(project[this.trail[i - 1]], project[this.trail[i]], '#ffeaaab5', 1.8)
    if (this.selected != null && F.points[4 * this.selected] >= 0) {
      const [x, y] = project[F.points[4 * this.selected]]
      c.strokeStyle = 'white'
      c.lineWidth = 1.5
      c.beginPath()
      c.arc(x, y, Math.max(10, sz * 1.6), 0, tau)
      c.stroke()
    }
    c.fillStyle = '#bbcee5'
    c.font = '11px Plex'
    const scale = S < 2.7 ? 50 : 20
    line([18, H - 83], [18 + S * scale, H - 83], '#c9dbee', 2)
    c.fillText(scale + ' µm', 18, H - 90)
  }
}
