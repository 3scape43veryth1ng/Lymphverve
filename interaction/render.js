import { deform, branches, drains, inlet, outlet, H, clamp, radius2 } from '../mouse/flow.js'
import { grid, colors, Random, types, genes, signalNames } from './live.js'
const tau = Math.PI * 2
const rgb = (s, a) =>
  s +
  Math.round(clamp(a) * 255)
    .toString(16)
    .padStart(2, '0')
const canvas = (w, h) => {
  const c = document.createElement('canvas')
  c.width = w
  c.height = h
  return c
}
function circle(c, x, y, r, col) {
  c.beginPath()
  c.arc(x, y, r, 0, tau)
  c.fillStyle = col
  c.fill()
}
function line(c, pts, color, w = 1) {
  c.strokeStyle = color
  c.lineWidth = w
  c.beginPath()
  for (let i = 0; i < pts.length; i++) c.lineTo(pts[i][0], pts[i][1])
  c.stroke()
}
function glow(c, x, y, r, col, alpha) {
  const g = c.createRadialGradient(x, y, 0, x, y, r)
  g.addColorStop(0, rgb(col, alpha))
  g.addColorStop(0.64, rgb(col, 0.45 * alpha))
  g.addColorStop(1, col + '00')
  c.fillStyle = g
  c.fillRect(x - r, y - r, 2 * r, 2 * r)
}
const sprite = (col) => {
  const p = canvas(64, 64),
    c = p.getContext('2d')
  glow(c, 32, 32, 32, col, 0.33)
  const g = c.createRadialGradient(25, 24, 0, 32, 32, 16)
  g.addColorStop(0, '#f3ffff')
  g.addColorStop(0.32, col)
  g.addColorStop(0.75, col + 'bc')
  g.addColorStop(0.91, col + '77')
  g.addColorStop(1, col + 'ec')
  circle(c, 32, 32, 16, g)
  return p
}
const ramp = [
  '#344478',
  '#436cbd',
  '#449aeb',
  '#35c5d9',
  '#46eab6',
  '#cee896',
  '#ffdd77',
  '#fe9a64',
  '#ff557e',
]
const sprites = [...colors, ...ramp].map(sprite)
const sq = (t) => t * t
export class View {
  constructor(el) {
    this.el = el
    this.ctx = el.getContext('2d')
    this.mode = 0
    this.channel = 0
    this.show = [true, true, true, false]
    this.visible = types.map(() => true)
    this.selected = 0
    this.cut = 100
    this.reset()
    this.trail = []
    this.history = []
    this.dots = []
    this.paths = []
    const r = new Random(6453)
    for (let n = 0; n < 16400; n++) {
      let a = r.next() * tau,
        v = 2 * r.next() - 1,
        q = Math.sqrt(1 - v * v)
      const rad = 1 + r.norm() * 0.018
      this.dots.push([...deform(q * Math.cos(a) * rad, v * rad, q * Math.sin(a) * rad), r.next()])
    }
  }
  reset() {
    this.yaw = -0.14
    this.pitch = 0.15
    this.roll = 0.57
    this.zoom = 1
    this.size = 1
    this.cx = 0
    this.cy = 0
    this.cache = null
  }
  setup() {
    const { clientWidth: w, clientHeight: h } = this.el
    if (!w || !h) return false
    const d = Math.min(2, Math.max(1.3, window.devicePixelRatio || 1))
    if (this.w !== w || this.h !== h || this.d !== d) {
      this.w = w
      this.h = h
      this.d = d
      this.cache = null
      this.el.width = Math.round(w * d)
      this.el.height = Math.round(h * d)
    }
    this.s = Math.min((w - 28) / 737, (h - 48) / 790) * this.zoom * this.size
    this.ox = w * 0.493 + this.cx
    this.oy = h * 0.51 + this.cy
    const a = Math.sin(this.yaw),
      b = Math.cos(this.yaw),
      f = Math.sin(this.pitch),
      g = Math.cos(this.pitch),
      u = Math.sin(this.roll),
      v = Math.cos(this.roll)
    this.m = [
      v * b - u * f * a,
      -u * g,
      v * a + u * f * b,
      u * b + v * f * a,
      v * g,
      u * a - v * f * b,
      -g * a,
      f,
      g * b,
    ]
    return true
  }
  P(x, y, z) {
    const m = this.m
    return [
      this.ox + this.s * (m[0] * x + m[1] * y + m[2] * z),
      this.oy + this.s * (m[3] * x + m[4] * y + m[5] * z),
      m[6] * x + m[7] * y + m[8] * z,
    ]
  }
  tube(c, A, B, C, D, col, size, seed) {
    const rng = new Random(seed),
      path = []
    for (let i = 0; i <= 70; i++) {
      const t = i / 70,
        u = 1 - t
      path.push(
        this.P(
          ...A.map((p, l) => p * u ** 3 + B[l] * 3 * u * u * t + C[l] * 3 * t * t * u + D[l] * t ** 3),
        ),
      )
    }
    let s = this.s * size
    c.lineCap = 'round'
    for (const [f, a] of [
      [1.8, 0.045],
      [1.3, 0.07],
      [1, 0.24],
      [0.82, 0.22],
      [0.43, 0.18],
    ])
      line(c, path, rgb(col, a), s * f)
    for (let j = 0; j < 24; j++) {
      const a = (rng.next() - 0.5) * s,
        ph = rng.next() * tau
      const ps = path.map(([x, y], i) => {
        const b = path[Math.max(0, i - 1)],
          d = path[Math.min(70, i + 1)],
          q = Math.atan2(d[1] - b[1], d[0] - b[0])
        const w = a + 0.1 * s * Math.sin(i * 0.103 + ph) + rng.norm() * 0.013 * s
        if (rng.next() < 0.095)
          circle(
            c,
            x - w * Math.sin(q),
            y + w * Math.cos(q),
            rng.next() * 0.076 * s,
            rgb(col, rng.next() * 0.72),
          )
        return [x - w * Math.sin(q), y + w * Math.cos(q)]
      })
      line(c, ps, rgb(j % 5 ? col : '#ddffff', 0.06 + 0.24 * sq((2 * a) / s)), 0.28 + 0.75 * rng.next())
    }
  }
  anatomy(c) {
    const s = this.s,
      rng = new Random(806)
    c.globalCompositeOperation = 'lighter'
    // Curved afferents, draining vessel, and stylized hilar artery/vein.
    inlet.forEach((p, i) => {
      const [x, y] = p,
        dx = x * 0.39,
        dy = y * (i === 0 ? 0.205 : 0.33)
      this.tube(
        c,
        p,
        [x + dx * 0.54 - 10, y + dy * 0.26, 10],
        [x + dx * 0.62 + dy * 0.3, y + dy * 0.94 - dx * 0.2, 26],
        [x + dx * 1.38, y + dy * 1.25, 7],
        '#4c9baf',
        i === 1 ? 16 : 12,
        54 + i,
      )
    })
    this.tube(c, [19, 8, 0], [197, -70, -22], [250, 54, -32], [453, -122, 4], '#5db7b0', 31, 714)
    this.tube(c, [48, 31, 3], [227, -26, 34], [201, 79, 2], [428, -32, 0], '#ed657d', 15, 32)
    this.tube(c, [32, 50, -12], [191, 9, 2], [280, 132, 6], [385, 30, -16], '#5294ed', 20, 38)
    for (const [n, q] of branches.entries()) {
      const v = n % 2 ? 1 : -1,
        col = v === 1 ? '#4076c5' : '#a13d58'
      this.tube(
        c,
        outlet,
        [outlet[0] * 0.8 + q[0] * 0.2, q[1] * 0.2 + v * 13, 6],
        [q[0] * 0.6 + outlet[0] * 0.4, q[1] * 0.7, q[2] * 0.7],
        q,
        col,
        4.6,
        n + 31,
      )
      const [x, y] = this.P(...q)
      glow(c, x, y, s * 18, '#ffb490', 0.55)
      circle(c, x, y, s * 4, '#fec4ac')
    }
    for (const [n, q] of drains.entries())
      this.tube(
        c,
        outlet,
        [65, q[1] * 0.33, 0],
        [q[0] * 0.65 + 21, q[1] * 0.66, q[2] * 0.65],
        q,
        '#318482',
        8,
        50 + n,
      )
    // Parametric capsule, diffuse radial shell, sparse connective fibers.
    for (let i = 0; i < 65; i++) {
      const v = (i - 32) / 32,
        r = Math.sqrt(1 - v * v)
      const p = this.P(...deform(0, v, 0))
      glow(c, p[0], p[1], s * (228 * r + 1), '#246d91', 0.02)
    }
    for (let j = 0; j < 180; j++) {
      let ps = [],
        a = (j / 180) * tau
      for (let i = -55; i <= 55; i++) {
        let v = i / 55,
          q = Math.sqrt(1 - v * v),
          b = a + 0.016 * Math.sin(12 * v + a * 17)
        ps.push(this.P(...deform(q * Math.cos(b), v, q * Math.sin(b))))
      }
      line(c, ps, '#70b5e012', 0.58)
    }
    for (let j = 0; j < 100; j++) {
      let ps = [],
        v = j / 50 - 1,
        q = Math.sqrt(1 - v * v)
      for (let i = 0; i <= 120; i++) {
        const b = (i / 120) * tau
        ps.push(
          this.P(...deform(q * Math.cos(b), v + 0.007 * Math.sin(6 * b + j * 0.13), q * Math.sin(b))),
        )
      }
      line(c, ps, '#6fbedb10', 0.6)
    }
    for (const [x, y, z, a] of this.dots) {
      const [px, py, pz] = this.P(x, y, z)
      if (pz > this.cut * 3.5) continue
      circle(c, px, py, s * (0.33 + a * 1.22), rgb(a < 0.79 ? '#73bedc' : '#b8ebff', 0.06 + a * 0.35))
    }
    c.globalCompositeOperation = 'source-over'
  }
  field(c, sim) {
    const col = [
        '#31c4e3',
        '#30d9ed',
        '#b892ff',
        '#ffab5e',
        '#9ce892',
        '#6debd0',
        '#ffb269',
        '#dc7bc9',
        '#64c9ff',
      ][this.channel],
      flow = this.mode === 1 && this.channel === 0
    const f = flow
        ? sim.hyd.speed
        : this.channel === 8
          ? sim.net.capacity
          : this.channel >= 5
            ? sim.net.chem[this.channel - 5]
            : sim.c[this.channel - 1],
      mx = Math.max(0.01, ...f)
    c.globalCompositeOperation = 'lighter'
    for (const i of grid.active) {
      if (this.channel === 8 && grid.region[i] !== 1 && !grid.exit[i]) continue
      const pos = grid.pos[i],
        [x, y, z] = this.P(...pos),
        u = f[i] / mx
      if (z > this.cut * 3.5 || u < 0.04) continue
      glow(c, x, y, this.s * 39, flow ? '#31c4e3' : col, 0.15 * u)
    }
    c.globalCompositeOperation = 'source-over'
  }
  flowlines(c, sim) {
    const f = sim.hyd
    if (!f.max) return
    for (let i = 0; i < grid.active.length; i += 4) {
      const j = grid.active[i],
        p = grid.pos[j],
        a = this.P(...p)
      if (a[2] > this.cut * 3.5 || f.speed[j] < 0.003) continue
      const d = 9 + 22 * Math.sqrt(f.speed[j] / f.max)
      const b = this.P(...p.map((x, k) => x + (f.v[k][j] * d) / f.speed[j]))
      const q = Math.atan2(b[1] - a[1], b[0] - a[0]),
        w = 3.6 * this.s
      const col = rgb('#a2fbff', clamp(0.45 + a[2] * 0.001, 0.18, 0.95))
      line(c, [a, b], col, 1.05)
      for (let t of [-0.55, 0.55])
        line(c, [b, [b[0] - w * Math.cos(q + t), b[1] - w * Math.sin(q + t)]], col, 1)
    }
  }
  draw(sim) {
    if (Math.abs(this.size - sim.scale) > 0.004) {
      this.size = sim.scale
      this.cache = null
    }
    if (!this.setup()) return
    const { ctx: c, w, h, s, d } = this,
      mode = this.mode
    c.setTransform(d, 0, 0, d, 0, 0)
    c.clearRect(0, 0, w, h)
    if (this.show[0]) {
      if (!this.cache) {
        this.cache = canvas(this.el.width, this.el.height)
        const b = this.cache.getContext('2d')
        b.scale(d, d)
        this.anatomy(b)
      }
      c.globalAlpha = mode === 0 ? 1 : 0.36
      c.drawImage(this.cache, 0, 0, w, h)
      c.globalAlpha = 1
    }
    if (mode === 1) this.field(c, sim)
    if ((this.show[2] || mode === 4) && this.visible[5]) {
      for (const e of sim.edges) {
        const a = this.P(e.a.x, e.a.y, e.a.z),
          b = this.P(e.b.x, e.b.y, e.b.z)
        if (Math.max(a[2], b[2]) > this.cut * 3.5) continue
        const d = clamp(0.64 + (a[2] + b[2]) * 0.0014, 0.25, 1)
        let level = e.force / 0.18
        if (this.channel === 1) level = 0.5 + e.strain * 7
        if (this.channel === 2) level = (e.a.focus + e.b.focus) / 2
        if (this.channel === 3) level = (e.a.yap + e.b.yap) / 2
        const col = mode === 4 ? ramp[Math.round(clamp(level) * 8)] : '#97d6ae'
        line(
          c,
          [a, b],
          rgb(col, d * (mode === 4 ? 0.92 : mode === 0 ? 0.25 : 0.085)),
          mode === 4 ? 1.6 : 0.75,
        )
      }
    }
    if (mode === 5 && this.computed !== sim.time) {
      this.computed = sim.time
      for (const o of sim.cells) {
        if (o.t > 1) continue
        let b = 0,
          t = 0
        for (let x = -1; x <= 1; x++)
          for (let y = -1; y <= 1; y++)
            for (let z = -1; z <= 1; z++) {
              const i = o.idx + x + 21 * y + 21 * 27 * z
              b += sim.pop[1][i]
              t += sim.pop[0][i]
            }
        o.local = (b - o.t + 1) / (t + b + 1)
      }
    }
    let dots = (this.screen = []),
      cell = sim.cells[this.selected],
      signal = mode === 2
    for (const o of sim.cells) {
      if (!this.visible[o.t]) continue
      const p = this.P(o.x, o.y, o.z)
      if (p[2] > this.cut * 3.5 || p[0] < -20 || p[0] > w + 20 || p[1] < -20 || p[1] > h + 20) continue
      p.push(o)
      dots.push(p)
    }
    dots.sort((a, b) => a[2] - b[2])
    for (const [x, y, z, o] of dots) {
      let type = o.t
      if (signal || mode === 3) {
        const v = signal ? o.signal[this.channel] : sim.expression(o, this.channel)
        type = 7 + Math.round(8 * clamp(v))
      }
      if (mode === 5 && o.t <= 1) {
        type = o.local > 0.5 ? 1 : 0
      }
      if (mode === 6 && o.t === 5) type = o.w[3] >= 0.5 ? 2 : o.sub === 2 ? 3 : o.sub === 0 ? 0 : 4
      const a = clamp(0.54 + z * 0.0025, 0.13, 1)
      const r = Math.max(1.7, s * (2.5 + o.rad * 0.28) * (0.5 + 0.48 * a))
      c.globalAlpha =
        (mode === 5
          ? o.t <= 1
            ? 0.15 + Math.abs(o.local - 0.5) * 1.7
            : 0.035
          : mode === 4
            ? o.t === 5
              ? 1
              : 0.045
            : mode === 1
              ? 0.18
              : 1) *
        a *
        (mode === 0 ? 0.84 : 1)
      if (mode === 7) {
        const marked = sim.cfg.primed && o.tag
        c.globalAlpha = o.partner ? 1 : marked ? 0.77 : o.t < 2 ? 0.095 : 0.035
        const R = r * (o.partner ? 1.6 : marked ? 1.16 : 0.82)
        c.drawImage(sprites[type], x - 2 * R, y - 2 * R, 4 * R, 4 * R)
      } else if (mode === 6) {
        c.globalAlpha = o.t === 5 ? 0.98 : o.t === 1 ? (sim.coreIds.has(o.uid) ? 1 : 0.36) : 0.035
        const R = o.t === 5 ? r * (o.w[3] >= 0.5 ? 1.75 : 1.28) : r
        c.drawImage(sprites[type], x - 2 * R, y - 2 * R, R * 4, R * 4)
      } else c.drawImage(sprites[type], x - 2 * r, y - 2 * r, r * 4, r * 4)
    }
    c.globalAlpha = 1
    if (mode === 6) {
      c.save()
      c.lineWidth = 1.6
      c.font = 'bold 12px Inter,sans-serif'
      for (const [j, o] of sim.regions.entries()) {
        const [x, y, z] = this.P(o.x / sim.scanScale, o.y / sim.scanScale, o.z / sim.scanScale)
        if (z > this.cut * 3.5) continue
        const r = (o.R * s) / sim.scanScale
        c.setLineDash(o.streak >= 3 ? [] : [4, 3])
        c.fillStyle = c.strokeStyle = o.streak >= 3 ? '#58fcd2' : '#f9d499'
        c.beginPath()
        c.arc(x, y, r, 0, 2 * Math.PI)
        c.stroke()
        c.fillText('#' + (j + 1), x + r + 3, y)
      }
      c.restore()
    }
    if (mode === 7 && this.visible[0] && this.visible[1]) {
      c.save()
      for (const pair of sim.net.active) {
        const a = this.P(pair.t.x, pair.t.y, pair.t.z),
          b = this.P(pair.b.x, pair.b.y, pair.b.z)
        if (Math.max(a[2], b[2]) > this.cut * 3.5) continue
        const color = pair.seconds >= 600 ? '#ffe5a1' : pair.seconds >= 30 ? '#85eadb' : '#92a7c6'
        const cx = (a[0] + b[0]) / 2,
          cy = (a[1] + b[1]) / 2
        const R = Math.hypot(a[0] - b[0], a[1] - b[1]) / 2 + Math.max(6, s * 6.4)
        c.strokeStyle = color
        c.lineWidth = pair.seconds >= 600 ? 1.9 : 1.1
        c.beginPath()
        c.arc(cx, cy, R, 0, Math.PI * 2)
        c.stroke()
        line(c, [a, b], color, 1.15)
        circle(c, a[0], a[1], Math.max(2.1, s * 2.6), '#43e5e0')
        circle(c, b[0], b[1], Math.max(2.1, s * 2.6), '#b294ff')
        if (s > 2.5 || pair.t === cell || pair.b === cell) {
          c.fillStyle = color
          c.font = 'bold 11px Inter,sans-serif'
          c.fillText(pair.seconds + ' s', cx + R + 4, cy - 2)
        }
      }
      c.restore()
    }
    if (mode === 1 && this.channel === 0) this.flowlines(c, sim)
    if (mode === 1 && this.channel > 0 && this.tracers) {
      for (const t of this.tracers.points) {
        if (t.species !== this.channel - 1) continue
        const p = this.P(...t.p)
        if (p[2] > this.cut * 3.5) continue
        line(
          c,
          t.tail.map((q) => this.P(...q)),
          '#ceebff68',
          1,
        )
        circle(c, p[0], p[1], 1.65, '#eaffff')
      }
    }
    if (this.show[1] && mode === 0 && this.zoom < 1.65) this.labels(c)
    if (cell && this.visible[cell.t]) {
      const [x, y, z] = this.P(cell.x, cell.y, cell.z)
      if (z <= this.cut * 3.5) {
        if (this.show[3] && this.trail.length > 1)
          line(
            c,
            this.trail.map((p) => this.P(...p)),
            '#ffdf8e',
            2.2,
          )
        const r = Math.max(11, s * cell.rad * 2.15)
        c.drawImage(sprites[cell.t], x - r, y - r, r * 2, r * 2)
        c.beginPath()
        c.arc(x, y, r + 1, 0, tau)
        c.lineWidth = 1.35
        c.strokeStyle = 'white'
        c.stroke()
        for (let i = 0; i < 4; i++) {
          const q = (i * tau) / 4
          line(
            c,
            [
              [x + Math.cos(q) * (r + 3), y + Math.sin(q) * (r + 3)],
              [x + Math.cos(q) * (r + 8), y + Math.sin(q) * (r + 8)],
            ],
            'white',
            1.4,
          )
        }
      }
    }
    // axis widget and orthographic scale
    const bar = s > 1.25 ? 50 : 100,
      x = 20,
      y = h - 25
    line(
      c,
      [
        [x, y - 4],
        [x, y],
        [x + (s * bar) / this.size, y],
        [x + (s * bar) / this.size, y - 4],
      ],
      '#b4c4d9',
      1,
    )
    c.font = '11px Inter, sans-serif'
    c.textAlign = 'left'
    c.fillStyle = '#b6c6db'
    c.fillText(bar + ' µm', x, y - 9)
    const a = w - 53,
      b = h - 49
    for (let k = 0; k < 3; k++) {
      const col = ['#fd8f9e', '#70e8bf', '#8fbaff'][k],
        u = this.m[k],
        v = this.m[k + 3]
      line(
        c,
        [
          [a, b],
          [a + 25 * u, b + 25 * v],
        ],
        col,
        1.5,
      )
      circle(c, a + 25 * u, b + 25 * v, 2.4, col)
      c.fillStyle = col
      c.textAlign = 'center'
      c.fillText('XYZ'[k], a + 36 * u, b + 36 * v + 4)
    }
    circle(c, a, b, 3, '#bed1de')
  }
  labels(c) {
    const labels = [
      ['유입 림프관', [-294, 8, 8], -1, -1],
      ['고내피세정맥', branches[9], 1, -1],
      ['림프동', drains[0], -1, 1],
      ['유출 림프관', [258, -2, 2], 1, 1],
    ]
    c.font = '500 12px Inter, "Noto Sans CJK KR", sans-serif'
    for (const [str, point, dir, dy] of labels) {
      const [x, y, z] = this.P(...point)
      if (this.w < 540 && (str === '유출 림프관' || str === '고내피세정맥')) continue
      if (z > this.cut * 3.5 || z < -110) continue
      let u = this.ox + dir * (this.w * 0.425 - 38),
        v = clamp(y + dy * this.s * (dir === 1 && dy === 1 ? 177 : 58), dir < 0 ? 130 : 84, this.h - 84)
      if ((u - x) * dir < 15 || Math.abs(u - x) > this.w * 0.52) continue
      const size = c.measureText(str).width
      u = clamp(u, size + 24, this.w - size - 24)
      const end = u - dir * 9
      c.shadowColor = '#07101e'
      c.shadowBlur = 4
      line(
        c,
        [
          [x, y],
          [x + dir * Math.min(Math.abs(end - x) * 0.67, 60), v],
          [end, v],
        ],
        '#b1cadaad',
        0.9,
      )
      circle(c, x, y, 2.9, '#d6e8ff')
      c.textAlign = dir === 1 ? 'left' : 'right'
      c.fillStyle = '#bccfe2'
      c.fillText(str, u, v + 4)
      c.shadowBlur = 0
    }
  }
  pick(x, y) {
    let closest = -1,
      d = 180
    for (let j = this.screen.length - 1; j >= 0; j--) {
      const [u, v, , o] = this.screen[j],
        l = sq(x - u) + sq(y - v)
      if (l < d) {
        d = l
        closest = o.id
        if (l < 12) break
      }
    }
    return closest
  }
}
// Procedural microscopy-like avatar for the currently selected simulated lineage.
export function avatar(el, t) {
  const c = el.getContext('2d'),
    col = colors[t],
    r = new Random(121 + t)
  c.clearRect(0, 0, 160, 160)
  glow(c, 80, 80, 80, col, 0.32)
  const g = c.createRadialGradient(62, 47, 3, 80, 80, 62)
  for (const [a, v] of [
    [0, '#f1ffff'],
    [0.27, col],
    [0.73, col + '66'],
    [0.89, col + '90'],
    [1, col],
  ])
    g.addColorStop(a, v)
  circle(c, 80, 80, 62, g)
  for (let i = 0; i < 1500; i++) {
    const a = r.next() * tau,
      b = (i < 550 ? 0.96 + r.norm() * 0.045 : Math.sqrt(r.next())) * 61,
      x = 80 + b * Math.cos(a),
      y = 80 + b * Math.sin(a)
    circle(c, x, y, r.next() * 4.5 + 0.5, rgb(i % 2 ? '#0b2535' : col, r.next() * 0.65))
    if (i % 4 === 0) circle(c, x - 1, y - 1, r.next() * 1.9, rgb('#efffff', r.next() * 0.72))
  }
}
