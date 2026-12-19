import { composition } from '../v15/readout.js'
import { organLayers } from '../v15/anatomy.js'
import { s, colors, observed, channels } from './model.js'
import { estimate, matchGroups } from './transfer.js'
export const programs = {
  'FDC program': 'fdc',
  'TRC program': 'trc',
  'MRC program': 'mrc',
  'CXCL12 stroma': 'crc',
  'Perivascular stroma': 'pv',
  'GC signaling': 'gcSignal',
  'Tfh program': 'help',
  'HEV adhesion': 'adhesion',
  'S1P clearance': 'clearance',
}
export const ramp = ['#1e2848', '#454e9b', '#6470d8', '#24bac9', '#5de5bf', '#fee285']
const shades = Array.from({ length: 100 }, (_, j) => {
  const t = ((ramp.length - 1) * j) / 99,
    i = Math.min(ramp.length - 2, Math.floor(t))
  const rgb = (hex) => [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16))
  const a = rgb(ramp[i]),
    b = rgb(ramp[i + 1])
  return 'rgb(' + a.map((v, k) => Math.round(v + (b[k] - v) * (t - i))).join(',') + ')'
})
const sprites = [...colors, ...shades].map((color) => {
  const q = document.createElement('canvas')
  q.width = q.height = 36
  const c = q.getContext('2d'),
    glow = c.createRadialGradient(18, 18, 1, 18, 18, 18)
  glow.addColorStop(0, color)
  glow.addColorStop(0.33, color)
  glow.addColorStop(0.47, color)
  glow.addColorStop(0.5, 'transparent')
  glow.addColorStop(1, 'transparent')
  c.fillStyle = color
  c.globalAlpha = 0.12
  c.beginPath()
  c.arc(18, 18, 15, 0, 6.29)
  c.fill()
  c.globalAlpha = 0.9
  c.fillStyle = glow
  c.fillRect(0, 0, 36, 36)
  c.globalAlpha = 0.6
  c.fillStyle = '#ebfaff'
  c.beginPath()
  c.arc(15, 15, 2.8, 0, 6.29)
  c.fill()
  return q
})
const regionColors = [
  '#ff8f9b',
  '#a5a1ff',
  '#7c65e4',
  '#70ad86',
  '#d697d1',
  '#19adba',
  '#ffe18a',
  '#b7a7ff',
  '#9061d5',
  '#699df0',
  '#ab7756',
  '#ff9c60',
  '#3287a8',
  '#74d0d6',
  '#587dc4',
  '#dc7b75',
  '#32dbba',
  '#dd5675',
  '#d488b1',
  '#364257',
]
const hex = new Path2D()
for (let i = 0; i < 6; i++) {
  const a = ((0.5 + i) * Math.PI) / 3
  hex.lineTo(Math.cos(a), Math.sin(a))
}
hex.closePath()
const scaleIndex = (x, cap) => Math.max(0, Math.min(99, Math.round((99 * x) / (cap || 1))))
function extent(values) {
  let lo = Infinity,
    hi = -Infinity
  for (const v of values) {
    lo = Math.min(lo, v)
    hi = Math.max(hi, v)
  }
  return [(lo + hi) / 2, hi - lo || 1]
}
export function mousePoints(data) {
  if (data.spatial) return data.rows.map((r) => [r.x, r.y])
  // Columns group observations by their nearest reference. No arbitrary UMAP.
  const offset = new Map()
  return data.rows.map((r) => {
    const i = offset.get(r.match) ?? 0
    offset.set(r.match, i + 1)
    return [r.match + 1.1 + (((i * 0.618034) % 1) - 0.5) * 0.83, 1 - (r.score ?? 0)]
  })
}
export class View {
  constructor(canvas, legend) {
    this.canvas = canvas
    this.ctx = canvas.getContext('2d')
    this.legend = legend
    this.reset()
  }
  reset() {
    this.yaw = -0.61
    this.tilt = 0.38
    this.roll = -0.31
    this.zoom = 1
    this.pan = [0, 0]
  }
  pick(x, y) {
    let h = -1,
      best = 22 ** 2
    for (let j = 0; j < this.px.length; j++) {
      const d = (this.px[j] - x) ** 2 + (this.py[j] - y) ** 2
      if (d < best) {
        best = d
        h = j
      }
    }
    return h
  }
  draw(o) {
    const { model: m, mode, visible, selected, history } = o
    const { canvas, ctx: c } = this
    const W = canvas.clientWidth,
      H = canvas.clientHeight,
      dpr = Math.min(2, window.devicePixelRatio || 1)
    if (!W || !H) return
    if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)) {
      canvas.width = Math.round(W * dpr)
      canvas.height = Math.round(H * dpr)
    }
    c.setTransform(dpr, 0, 0, dpr, 0, 0)
    c.clearRect(0, 0, W, H)
    const vol = mode === 'volume',
      mouse = mode === 'transfer',
      sc = mouse && !o.data.spatial
    const focus = mouse ? o.mouseRow : vol ? selected : o.spot
    const num = mouse ? o.data.rows.length : vol ? m.rows.length : s.xy.length
    if (this.px?.length !== num) {
      this.px = new Float32Array(num)
      this.py = new Float32Array(num)
    }
    const { px, py } = this
    const whole = vol && m.whole
    const X = W * (whole ? 0.467 : 0.5) + this.pan[0],
      Y = H * (whole ? 0.524 : 0.51) + this.pan[1]
    const pitch = Math.cos(this.tilt),
      p = Math.sin(this.tilt),
      a = Math.cos(this.yaw + (whole ? 0.93 : 0)),
      b = Math.sin(this.yaw + (whole ? 0.93 : 0)),
      u = Math.cos(this.roll + (whole ? 0.72 : 0)),
      v = Math.sin(this.roll + (whole ? 0.72 : 0))
    let scale = Math.min((W - 56) / (vol ? 6990 : 6500), (H - 92) / (vol ? 7950 : 7050)) * this.zoom
    if (whole) scale = Math.min((W - 22) / 10500, (H - 94) / 9700) * this.zoom
    const actualScale = scale
    if (whole) scale *= m.scale
    const transform = (x, y, z) => {
      const h = x * a + z * b,
        t = -x * b + z * a,
        k = y * pitch - t * p
      return [X + (h * u - k * v) * scale, Y + (k * u + h * v) * scale, y * p + t * pitch]
    }
    let field,
      tag,
      cap = 0
    if (mouse) {
      field = o.data.rows.map((r) => estimate(r, o.orth))
      tag = o.symbol + ' · estimate'
    } else if (!vol) {
      field = observed[o.layer]
      if (o.layer === 'density') field = m.density
      if (o.layer === 'gene') field = s.clusters.map((j) => s.means[j][o.gene])
      if (o.layer === 'tracer') field = m.tracer
      tag = o.layer === 'gene' ? s.genes[o.gene] + ' · mean' : o.layer
      if (o.layer === 'strain') field = m.mesh.strain
      if (['pressure', 'amplitude'].includes(o.layer)) field = m.mesh.fluid[o.layer]
      if (o.layer === 'spot') {
        const q = o.spotRNA
        field = q.raw.map((r, i) => Math.log1p((1e4 * r[o.spotGene]) / q.library[i]))
        tag = q.genes[o.spotGene] + ' · log1p CP10K'
      }
    } else if (o.color !== 'cells') {
      tag = o.color
      field = programs[tag]
        ? m.physiology.x[programs[tag]]
        : tag === 'Sinus access'
          ? m.traffic.access
          : tag === 'S1P contrast'
            ? m.traffic.contrast
            : composition.includes(tag)
              ? o.comparison.fields[composition.indexOf(tag)]
              : tag === 'Pressure'
                ? m.mesh.fluid.pressure
                : tag === 'IL-7'
                  ? m.il7
                  : tag === 'Pseudotime'
                    ? null
                    : tag === 'Tracer'
                      ? m.tracer
                      : m.fields[channels.indexOf(tag)]
    }
    if (field) for (const value of field) cap = Math.max(cap, value ?? 0)
    const pt = vol && o.color === 'Pseudotime'
    this.legend(pt ? 'Model pseudotime · gray = missing' : field ? tag : '', pt ? 1 : cap)
    const sparse = m.active < 2000
    const scaffold = () => {
      const [dx, dy, dz] = m.mesh.displacement
      const points = s.xy.map(([x, y], i) =>
        vol
          ? transform(x + dx[i], y + dy[i], dz[i])
          : [X + (x + dx[i]) * scale, Y + (y + dy[i]) * scale],
      )
      c.lineWidth = vol ? 0.78 : 1
      for (let k = 0; k < 4; k++) {
        c.beginPath()
        for (let e = 0; e < s.edges.length; e++) {
          if (!m.mesh.enabled[e] || Math.min(3, Math.floor(m.mesh.weight[e] * 4)) !== k) continue
          const [i, j] = s.edges[e],
            p = points[i],
            q = points[j]
          c.moveTo(p[0], p[1])
          c.lineTo(q[0], q[1])
        }
        c.strokeStyle =
          'rgba(119,213,218,' + (vol ? (sparse ? 0.068 : 0.035) : 0.15) * (k + 1) + ')'
        c.stroke()
      }
    }
    if (vol) {
      const clip = whole && o.cut < 100 ? (o.cut * 54) / m.scale : Infinity
      const layers = whole
        ? organLayers(
            c,
            o,
            transform,
            scale,
            W,
            H,
            this.zoom,
            clip,
            field,
            (value) => shades[scaleIndex(value, cap)],
          )
        : null
      layers?.back()
      if (sparse && !whole) {
        // The tissue underlay is a single measured XY section, independent of agent depth.
        for (let i = 0; i < s.xy.length; i++) {
          const [x, y] = transform(s.xy[i][0], s.xy[i][1], 0)
          const a = observed.B[i],
            b = observed.T[i]
          c.globalAlpha = 0.09 + 0.25 * Math.max(a, b)
          c.fillStyle = colors[a > b ? 0 : 1]
          c.beginPath()
          c.arc(x, y, Math.max(1.7, scale * 35), 0, 2 * Math.PI)
          c.fill()
        }
        c.globalAlpha = 1
      }
      if (o.mesh && !whole) scaffold()
      const buckets = Array.from({ length: 38 }, () => [])
      for (let h = 0; h < num; h++) {
        if ((whole && !o.flags.agents) || !m.alive[h] || !visible[m.g[h]]) {
          px[h] = NaN
          continue
        }
        const i = h * 3,
          [x, y, d] = transform(m.xy[i], m.xy[i + 1], m.xy[i + 2])
        if (d > clip) {
          px[h] = NaN
          continue
        }
        px[h] = x
        py[h] = y
        if (x < -20 || x > W + 20 || y < -20 || y > H + 20) continue
        buckets[Math.min(37, Math.max(0, Math.floor(19 + d / 160)))].push(h)
      }
      const size = sparse
        ? Math.min(35, Math.max(14, scale * 220))
        : Math.min(25, Math.max(3.8, scale * 85))
      for (let j = 0; j < buckets.length; j++) {
        if (j === 18) layers?.middle()
        c.globalAlpha = sparse ? 0.6 + 0.01 * j : Math.min(0.94, 0.028 + 0.00082 * j * j)
        const r = size * (0.64 + j * 0.018)
        for (const h of buckets[j]) {
          const sprite = pt
            ? Number.isFinite(m.statePosition[h])
              ? colors.length + scaleIndex(m.statePosition[h], 1)
              : 11
            : field
              ? colors.length + scaleIndex(field[m.spot[h]], cap)
              : m.g[h]
          c.drawImage(sprites[sprite], px[h] - r / 2, py[h] - r / 2, r, r)
        }
      }
      c.globalAlpha = 1
      layers?.front()
      if (history.length > 1 && Number.isFinite(px[focus])) {
        c.strokeStyle = '#fdedb8'
        c.lineWidth = 1.4
        c.beginPath()
        for (const point of history) {
          const [x, y] = transform(...point.slice(1, 4).map((x) => x / m.scale))
          c.lineTo(x, y)
        }
        c.stroke()
      }
      if (W > 400) {
        const [ox, oy] = [W - 54, H - 49]
        for (let i = 0; i < 3; i++) {
          const u = [0, 0, 0]
          u[i] = 26 / scale
          let [x, y] = transform(...u)
          x += ox - X
          y += oy - Y
          c.lineWidth = 1.3
          c.fillStyle = c.strokeStyle = ['#f1879c', '#52e5d0', '#71a1ff'][i]
          c.beginPath()
          c.moveTo(ox, oy)
          c.lineTo(x, y)
          c.stroke()
          c.font = '10px IBM Plex Mono'
          c.fillText('XYZ'[i], x + (x - ox) * 0.28 - 3, y + (y - oy) * 0.28 + 3)
        }
      }
    } else if (mouse) {
      const [xc, dx] = extent(o.points.map((r) => r[0])),
        [yc, dy] = extent(o.points.map((r) => r[1]))
      const sx = ((W - 146) / dx) * this.zoom,
        sy = ((H - 184) / dy) * this.zoom
      for (let h = 0; h < num; h++) {
        const [x, y] = o.points[h],
          row = o.data.rows[h]
        px[h] = X + (x - xc) * (sc ? sx : Math.min(sx, sy))
        py[h] = Y + 14 + (y - yc) * (sc ? sy : Math.min(sx, sy))
        c.fillStyle = field[h] === null ? '#46536c' : shades[scaleIndex(field[h], cap)]
        c.beginPath()
        c.arc(
          px[h],
          py[h],
          Math.max(1.6, Math.min(sc ? 3 : 9, Math.sqrt((W * H) / num) * 0.28 * this.zoom)),
          0,
          6.29,
        )
        c.fill()
        if (sc && row.match >= 0 && h === focus) {
          c.font = '11px IBM Plex Mono'
          c.fillStyle = '#e6f0fd'
          c.fillText(matchGroups[row.match], px[h] - 8, 90)
        }
      }
    } else {
      for (let h = 0; h < num; h++) {
        const [x, y] = s.xy[h]
        px[h] = X + x * scale
        py[h] = Y + y * scale
        c.fillStyle = field ? shades[scaleIndex(field[h], cap)] : regionColors[s.regions[h]]
        c.save()
        c.translate(px[h], py[h])
        c.scale(scale * 54, scale * 54)
        c.fill(hex)
        c.restore()
      }
    }
    if (!mouse && !vol && o.mesh && !m.whole) scaffold()
    if (!mouse) {
      scale = actualScale
      const len = scale * 1000 > W * 0.22 ? 100 : 1000
      c.fillStyle = c.strokeStyle = '#abc1da'
      c.font = '10px IBM Plex Mono'
      c.lineWidth = 1
      c.fillText(len === 100 ? '100 µm' : '1 mm', 20, H - 39)
      c.beginPath()
      c.moveTo(20, H - 34)
      c.lineTo(20, H - 30)
      c.lineTo(20 + len * scale, H - 30)
      c.lineTo(20 + len * scale, H - 34)
      c.stroke()
    }
    if (focus >= 0 && Number.isFinite(px[focus])) {
      const x = px[focus],
        y = py[focus]
      c.strokeStyle = '#e2ffff'
      c.lineWidth = 1.5
      c.shadowBlur = 4
      c.shadowColor = '#04162b'
      c.beginPath()
      c.arc(x, y, vol ? 12 : 9, 0, 6.29)
      c.stroke()
      for (let j = 0; j < 4; j++) {
        const a = j * 1.5708
        c.beginPath()
        c.moveTo(x + Math.cos(a) * 10, y + Math.sin(a) * 10)
        c.lineTo(x + Math.cos(a) * 16, y + Math.sin(a) * 16)
        c.stroke()
      }
      c.shadowBlur = 0
    }
  }
}
