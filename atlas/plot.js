import { credit } from '../v10/credit.js'
import { colors, roleNames, roles, csv } from './data.js'
import { axial, axes } from './hex.js'
import { unitName, format, pct, esc } from './utils.js'
const sqrt3 = Math.sqrt(3)
const corners = Array.from({ length: 6 }, (_, i) => [
  Math.sin((Math.PI * i) / 3),
  Math.cos((Math.PI * i) / 3),
])
function blend(a, b, k) {
  return (
    '#' +
    a
      .map((v, i) =>
        Math.round(v * (1 - k) + b[i] * k)
          .toString(16)
          .padStart(2, '0'),
      )
      .join('')
  )
}
export function shade(plot, b) {
  if (b.value == null) return '#26384c'
  if (plot.mode === 'type') return colors[b.value] || colors.Unk
  const v = Math.min(1, Math.max(0, b.value / plot.max))
  if (plot.mode === 'bt')
    return v <= 0.5
      ? blend([56, 220, 190], [62, 86, 123], v * 2)
      : blend([62, 86, 123], [189, 137, 255], (v - 0.5) * 2)
  return v <= 0.5
    ? blend([30, 57, 95], [51, 179, 191], v * 2)
    : blend([51, 179, 191], [255, 217, 113], (v - 0.5) * 2)
}
export function valueLabel(plot, b) {
  if (!b || b.value == null) return 'No data'
  if (plot.mode === 'type') return roleNames[b.value] || 'Tie'
  return ['gene', 'n', 'cx', 'cc', 'lt', 'residual'].includes(plot.mode) ? format(b.value) : pct(b.value)
}
export function measureName(p) {
  const v = p.view
  if (p.mode === 'gene')
    return (
      p.gene +
      ' · ' +
      (v.sim
        ? 'Reference CP10K'
        : v.norm === 'relative'
          ? 'Relative expression'
          : v.norm === 'none'
            ? 'No data'
            : 'CP10K')
    )
  if (p.mode === 'native') return p.gene + '  · source label fraction'
  if (p.mode === 'bt') return 'B / (B + T)'
  if (p.mode === 'type') return 'Dominant type'
  if (p.mode === 'n') return 'Observations'
  if (p.mode === 'frc') return 'Stromal fraction'
  if (p.mode === 'fdc') return 'FDC fraction'
  if (p.mode === 'residual') return 'Relative residual'
  if (['cx', 'cc', 'lt'].includes(p.mode))
    return { cx: 'CXCL13', cc: 'CCL19/21', lt: 'LT' }[p.mode] + '  · model index'
  return (roleNames[p.mode] || '') + ' fraction'
}
const font = 'Inter, "Noto Sans CJK KR", sans-serif'
function canvas(el) {
  const w = el.clientWidth,
    h = el.clientHeight
  if (w < 1 || h < 1) return
  const dpi = Math.min(2, Math.max(1, window.devicePixelRatio))
  if (el.width !== Math.round(w * dpi) || el.height !== Math.round(h * dpi)) {
    el.width = Math.round(w * dpi)
    el.height = Math.round(h * dpi)
  }
  const c = el.getContext('2d')
  c.setTransform(dpi, 0, 0, dpi, 0, 0)
  c.clearRect(0, 0, w, h)
  return { c, w, h }
}
export function layout(p, W, H, pan = { x: 0, y: 0, z: 1 }) {
  const { extent: b } = p.view,
    dx = b.x1 - b.x0,
    dy = b.y1 - b.y0
  const s = Math.min((W - 52) / (dx + p.pitch * 1.55), (H - 48) / (dy + p.pitch * 1.55)) * pan.z
  const x = W / 2 + pan.x - s * (b.x0 + dx / 2),
    y = H / 2 + pan.y - s * (b.y0 + dy / 2)
  const goal = Math.min(W * 0.18, 85) / s
  const pow = 10 ** Math.floor(Math.log10(goal))
  const length = Number(([5, 2, 1].find((v) => v <= goal / pow) * pow).toPrecision(4))
  return { x, y, s, r: ((p.pitch * s) / sqrt3) * 0.935, length }
}
function polygon(c, x, y, r) {
  c.beginPath()
  for (const [a, b] of corners) c.lineTo(x + a * r, y + b * r)
  c.closePath()
}
function triad(c, w, h, name1, name2) {
  c.save()
  c.translate(w - 40, h - 38)
  c.strokeStyle = '#859bb4'
  c.beginPath()
  c.moveTo(0, 20)
  c.lineTo(0, 0)
  c.lineTo(20, 0)
  c.stroke()
  c.font = '10px Plex'
  c.fillStyle = '#95abc1'
  c.fillText(name1, 23, 3)
  c.fillText(name2, -3, 31)
  c.restore()
}
export function paint(el, p, pan, chosen) {
  const a = canvas(el)
  if (!a) return
  const { c, w, h } = a
  const l = layout(p, w, h, pan)
  el.layout = l
  if (!p.bins.size) {
    c.fillStyle = '#bcd1e7'
    c.font = '14px ' + font
    c.textAlign = 'center'
    c.fillText('No cell centers in this slice.', w / 2, h / 2)
    return
  }
  c.lineWidth = 0.65
  for (const b of p.bins.values()) {
    const x = b.x * l.s + l.x,
      y = b.y * l.s + l.y
    if (x + l.r < 0 || x - l.r > w || y + l.r < 0 || y - l.r > h) continue
    polygon(c, x, y, l.r)
    c.fillStyle = shade(p, b)
    c.fill()
  }
  if (p.drawLines) {
    c.save()
    c.lineCap = 'round'
    for (const {
      points: [a, b],
      width,
      color,
      kind,
    } of p.drawLines) {
      c.beginPath()
      c.moveTo(l.x + l.s * a[0], l.y + l.s * a[1])
      c.lineTo(l.x + l.s * b[0], l.y + l.s * b[1])
      c.globalAlpha = 0.8
      if (!['scs', 'capsule'].includes(kind)) {
        c.strokeStyle = '#081426'
        c.lineWidth = width + 2
        c.stroke()
      }
      c.strokeStyle = color
      c.lineWidth = width
      c.stroke()
    }
    c.restore()
  }
  const b = p.bins.get(chosen)
  if (b) {
    polygon(c, l.x + l.s * b.x, l.y + l.s * b.y, l.r)
    c.strokeStyle = '#06111c'
    c.lineWidth = 4
    c.stroke()
    c.strokeStyle = '#ffffff'
    c.lineWidth = 1.9
    c.stroke()
  }
  c.save()
  c.fillStyle = '#0a1522ce'
  c.fillRect(12, h - 47, Math.max(69, l.length * l.s + 12), 37)
  c.fillStyle = '#d8e5ef'
  c.fillRect(18, h - 18, l.length * l.s, 2)
  c.font = '11px Plex'
  c.fillText(l.length + ' ' + unitName(p.view.unit), 18, h - 25)
  c.restore()
  c.lineWidth = 1.1
  const [i, j] = p.view.sim ? axes[p.view.plane] : [0, 1]
  triad(c, w, h, 'XYZ'[i], 'XYZ'[j])
}
export function pick(el, p, x, y) {
  const l = el.layout
  if (!l) return
  const [a, b] = p.view.origin || [0, 0]
  const X = (x - l.x) / l.s - a,
    Y = (y - l.y) / l.s - b
  return p.bins.get(axial(X, Y, p.pitch).join(','))
}
// Orthographic overview of the *same* simulation geometry and slab, independent of the free-view camera.
export function overview(el, sim, plot) {
  const a = canvas(el)
  if (!a) return
  const { c, w, h } = a,
    { plane, depth, thick } = plot.view,
    g = sim.geometry
  const [u, v, n] = axes[plane],
    s = Math.min(w / 2.35, h / 1.81)
  const project = (p) => [
    w / 2 + (s * (p[1] + p[0] * 0.55)) / (330 * g.s),
    h / 2 + (s * (p[0] * 0.54 - p[2] + p[1] * -0.24)) / (330 * g.s),
  ]
  const point = (a, b, d) => {
    const p = []
    p[u] = a
    p[v] = b
    p[n] = d
    return project(p)
  }
  const L = g.axisLimits
  const path = (d) => {
    c.beginPath()
    for (const [i, j] of [
      [-1, -1],
      [-1, 1],
      [1, 1],
      [1, -1],
    ])
      c.lineTo(...point(i * L[u], j * L[v], d))
    c.closePath()
  }
  c.fillStyle = '#addbf434'
  for (let i = 0; i < g.sites.length; i += 5) {
    const p = g.sites[i]
    c.fillRect(...project(p), 1.05, 1.05)
  }
  for (const d of [depth - thick / 2, depth + thick / 2]) {
    path(d)
    c.fillStyle = '#3adcca24'
    c.fill()
    c.strokeStyle = '#71eed4ab'
    c.lineWidth = 0.7
    c.stroke()
  }
  for (const b of plot.bins.values()) {
    const p = point(b.x, b.y, depth)
    c.fillStyle = shade(plot, b)
    c.fillRect(...p, 2, 2)
  }
}
export function svgMap(plot, label) {
  const width = 980,
    H = 660,
    top = 85,
    l = layout(plot, width, H)
  const { view: v } = plot
  const path =
    corners
      .map(([x, y], i) => (i ? 'L' : 'M') + (x * l.r).toFixed(3) + ' ' + (y * l.r).toFixed(3))
      .join('') + 'Z'
  let s =
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 980 845" width="980" height="845"><rect width="980" height="845" fill="#0c1826"/><g fill="#e5f6ff" font-family="sans-serif"><text x="35" y="40" font-size="21">' +
    esc(label) +
    '</text><text x="35" y="70" font-size="15">' +
    esc(
      [
        measureName(plot),
        v.metric,
        'Pitch ' + plot.pitch + ' ' + unitName(v.unit),
        v.sim ? v.plane.toUpperCase() + ' · ' + v.depth + ' ± ' + v.thick / 2 + ' µm' : 'Measured section',
      ].join('   /   '),
    ) +
    '</text><defs><path id="h" d="' +
    path +
    '"/></defs>'
  for (const b of plot.bins.values())
    s +=
      '<use href="#h" x="' +
      (l.x + l.s * b.x).toFixed(3) +
      '" y="' +
      (top + l.y + l.s * b.y).toFixed(3) +
      '" fill="' +
      shade(plot, b) +
      '"><title>' +
      esc(b.key + ' · ' + valueLabel(plot, b) + ' · n=' + b.n) +
      '</title></use>'
  if (plot.drawLines?.length) {
    s += '<g id="section-structures" fill="none" stroke-linecap="round" stroke-opacity=".80">'
    for (const {
      points: [a, b],
      width,
      color,
      kind,
    } of plot.drawLines) {
      const path =
        'M' +
        (l.x + l.s * a[0]).toFixed(3) +
        ' ' +
        (top + l.y + l.s * a[1]).toFixed(3) +
        ' L' +
        (l.x + l.s * b[0]).toFixed(3) +
        ' ' +
        (top + l.y + l.s * b[1]).toFixed(3)
      if (!['scs', 'capsule'].includes(kind))
        s += '<path stroke="#081426" stroke-width="' + (width + 2) + '" d="' + path + '"/>'
      s += '<path stroke="' + color + '" stroke-width="' + width + '" d="' + path + '"/>'
    }
    s += '</g>'
  }
  s +=
    '<path stroke="#edffff" stroke-width="2" d="M35 730 h' +
    l.length * l.s +
    '"/><text x="35" y="718">' +
    l.length +
    ' ' +
    unitName(v.unit) +
    '</text>'
  if (plot.mode === 'type') {
    const keyList = Object.keys(colors).filter((k) =>
      Array.from(plot.bins.values()).some((b) => b.value === k),
    )
    keyList.forEach((k, i) => {
      const x = 33 + (i % 7) * 135,
        y = 774 + Math.floor(i / 7) * 25
      s +=
        '<circle cx="' +
        x +
        '" cy="' +
        y +
        '" r="6" fill="' +
        colors[k] +
        '"/><text x="' +
        (x + 13) +
        '" y="' +
        (y + 4) +
        '" font-size="13">' +
        esc(roleNames[k] || 'Tie') +
        '</text>'
    })
  } else {
    for (let j = 0; j < 80; j++)
      s +=
        '<rect x="' +
        (35 + j * 6) +
        '" y="764" width="6.1" height="13" fill="' +
        shade(plot, { value: (plot.max * j) / 79 }) +
        '"/>'
    s +=
      '<text x="35" y="801">0</text><text x="475" y="801">' +
      esc(format(plot.max)) +
      '</text><text x="560" y="777">Gray · no data</text>'
  }
  if (typeof __NETWORK_BUILD__ !== 'undefined' && __NETWORK_BUILD__)
    s += '<text x="35" y="831" font-size="13" fill="#bbcfdd">' + esc(credit) + '</text>'
  return s + '</g></svg>'
}
export function exportGrid(p, label, detail = false) {
  const head = [
    'dataset',
    'plane',
    'axis_u',
    'axis_v',
    'depth',
    'thickness',
    'unit',
    'pitch',
    'q',
    'r',
    'center_u',
    'center_v',
    'n',
    'basis',
    'metric',
    'value',
    'gene_n',
    'mean_fit_error',
    ...roles,
  ]
  if (detail)
    head.push(
      'id',
      'original_label',
      'u',
      'v',
      'normal',
      'residual',
      'gene_value',
      ...roles.map((k) => 'weight_' + k),
    )
  const out = [head],
    v = p.view
  const [du, dv] = v.sim ? axes[v.plane] : [0, 1]
  for (const b of p.bins.values()) {
    const row = [
      label,
      v.plane || '',
      'XYZ'[du],
      'XYZ'[dv],
      v.depth ?? '',
      v.thick ?? '',
      unitName(v.unit),
      p.pitch,
      b.q,
      b.r,
      b.x,
      b.y,
      b.n,
      v.metric,
      measureName(p),
      b.value,
      b.exprN,
      b.valid ? b.err / b.valid : null,
      ...roles.map((k) => b.counts[k] || 0),
    ]
    if (detail)
      for (const r of b.entries)
        out.push([
          ...row,
          r.id,
          r.label,
          r.x,
          r.y,
          r.z ?? '',
          r.err ?? '',
          p.mode === 'gene' ? (r.expr ?? '') : '',
          ...roles.map((k) => r.weights[k] || 0),
        ])
    else out.push(row)
  }
  return csv(out)
}
