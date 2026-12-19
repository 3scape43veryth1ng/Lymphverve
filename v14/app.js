import { credit } from '../v10/credit.js'
import { Human, cells, s, colors, groups, channels, validate, contextProfile } from './model.js'
import { bridge, transfer, matchGroups, estimate, transferCSV } from './transfer.js'
import { View, mousePoints, ramp } from './view.js'
import { csv } from '../atlas/data.js'
import visium from '../atlas/examples/visium_pbs.csv'
import single from '../atlas/examples/sc_mouse.csv'
const $ = (id) => document.getElementById(id)
const set = (id, t) => ($(id).textContent = t)
const fmt = (x) => x.toLocaleString('en-US')
const fixed = (v, d = 2) => (Number.isFinite(v) ? v.toFixed(d) : '—')
const el = (tag, t = '') => {
  const node = document.createElement(tag)
  node.textContent = t
  return node
}
const option = (id, text, value) => $(id).add(new Option(text, value))
const signalColors = ['#b292ff', '#4ae0cf', '#5eabff', '#ffa584', '#f5c770']
const groupLabels = [
  'B cells',
  'CD4 T cells',
  'CD8 T cells',
  'Other T cells',
  'Regulatory T',
  'Plasma cells',
  'NK / ILC / NKT',
  'Myeloid',
  'Dendritic',
  'Stromal',
  'Endothelial',
  'Other',
]
const markerKeys = [
  'MS4A1',
  'CD79A',
  'CD3D',
  'CD3E',
  'CCR7',
  'CXCR5',
  'IL7R',
  'CCL19',
  'CCL21',
  'BCL6',
  'MKI67',
  'AICDA',
  'JCHAIN',
  'CD68',
  'PECAM1',
]
const fallback = [0, 1, 2, 3, 3, 4, 8, 6, 5, 12, 10, null]
const o = {
  mode: 'volume',
  color: 'cells',
  layer: 'GC',
  gene: 0,
  visible: groups.map(() => true),
  selected: 0,
  history: [],
  mouseRow: 0,
}
let running = false,
  spin = false,
  mark = 0,
  timer
const redraw = () => view.draw(o)
const view = new View($('view'), (tag, cap) => {
  $('legend').hidden = !tag
  set('legendTitle', tag)
  set('max', cap >= 0.01 ? fixed(cap) : cap.toExponential(1))
})
document.querySelector('.ramp').style.background =
  'linear-gradient(to right,' + ramp.join(',') + ')'
function notify(text) {
  set('message', text)
  $('message').hidden = false
  clearTimeout(timer)
  timer = setTimeout(() => ($('message').hidden = true), 6500)
}
function item(node, name, value) {
  const line = el('div')
  line.className = 'row'
  line.append(el('span', name), el('b', value))
  node.append(line)
}
function bar(node, name, value, max, color) {
  const line = el('div')
  line.className = 'bar'
  line.title = name
  const track = el('div'),
    fill = el('em')
  fill.style.setProperty('--dot', color)
  fill.style.width = Math.min(100, (value / (max || 1)) * 100) + '%'
  track.append(fill)
  line.append(el('span', name), track, el('b', fixed(value)))
  node.append(line)
}
function dotList(node, counts, interactive) {
  node.replaceChildren()
  counts.forEach((num, g) => {
    if (!num) return
    const line = el(interactive ? 'button' : 'div')
    line.className = 'grow'
    const dot = el('i')
    dot.style.setProperty('--dot', colors[g])
    line.append(dot, el('span', groupLabels[g]), el('b', fmt(num)))
    if (interactive) {
      line.setAttribute('aria-pressed', o.visible[g])
      line.title = 'Toggle ' + groupLabels[g]
      line.insertAdjacentHTML('beforeend', '{{Eye}}')
      line.onclick = () => {
        if (o.visible[g] && !counts.some((n, j) => n && j !== g && o.visible[j])) return
        o.visible[g] = !o.visible[g]
        line.setAttribute('aria-pressed', o.visible[g])
        if (!o.visible[o.model.g[o.selected]])
          select(o.model.rows.findIndex((r, h) => o.visible[o.model.g[h]]))
        redraw()
      }
    }
    node.append(line)
  })
}
function bars(node, genes, values, preferred = markerKeys) {
  node.replaceChildren()
  const order = preferred.filter((k) => genes.includes(k))
  for (const k of genes.slice().sort((a, b) => values[genes.indexOf(b)] - values[genes.indexOf(a)]))
    if (!order.includes(k)) order.push(k)
  const best = order.slice(0, 10)
  const max = Math.max(0.01, ...best.map((k) => values[genes.indexOf(k)]))
  for (const k of best) bar(node, k, values[genes.indexOf(k)], max, '#74a9ff')
}
function expression() {
  const m = o.model,
    d = m.data,
    { id, group } = m.info(o.selected),
    i = o.spot
  const kind = $('expr').value
  const keys =
    group === 'B'
      ? ['MS4A1', 'CD79A', 'CXCR5', 'CR2', 'AICDA', 'BCL6', 'MKI67', 'RGS13', 'CCR7', 'CD19']
      : group === 'Plasma'
        ? ['JCHAIN', 'XBP1', 'MZB1', 'IGHG1', 'CD38', 'PRDM1']
        : ['CD3D', 'CD3E', 'IL7R', 'CCR7', 'CD4', 'CD8A', 'FOXP3', 'CD68', 'CCL19', 'CCL21']
  if (kind === 'context') {
    const q = contextProfile(group, m.info(o.selected).state, m.spot[o.selected])
    if (!q) {
      $('rna').replaceChildren()
      set('units', 'No state reference for this group.')
      return
    }
    bars($('rna'), q.genes, q.values, keys)
    set(
      'units',
      'Estimated from human ' +
        group +
        ' state profiles · ' +
        (group === 'B' ? 'log1p mean CP10K' : 'mean log1p CP10K') +
        ' · selected cell location',
    )
  } else if (kind === 'cell') {
    bars($('rna'), d.genes, d.expression[id], keys)
    set('units', 'Measured RNA · selected cell · log1p CP10K')
  } else if (kind === 'ref' || kind === 'pooled') {
    const j = fallback[m.g[o.selected]]
    if (j === null) {
      $('rna').replaceChildren()
      set('units', 'No reference match for this type.')
      return
    }
    if (kind === 'pooled') {
      const values = bridge.pooled[bridge.types[j]]
      if (!values) {
        $('rna').replaceChildren()
        set('units', 'No pooled match for this type.')
        return
      }
      bars($('rna'), bridge.genes, values, keys)
      set(
        'units',
        'CellWarp RV9 · pooled Census ' + bridge.types[j] + ' mean · cross-tissue log1p CP10K',
      )
      return
    }
    bars($('rna'), bridge.genes, bridge.humanMeans[j], keys)
    set('units', 'Tabula Sapiens · multi-organ ' + bridge.types[j] + ' mean · log1p CP10K')
  } else {
    bars($('rna'), s.genes, s.means[s.clusters[i]], keys)
    set('units', 'Visium cluster ' + s.clusters[i] + ' · normalized marker means across spots')
  }
}
function inspect() {
  const m = o.model,
    d = m.data,
    c = d.categories,
    info = m.info(o.selected)
  const { row, label, position, pt, context, id, state } = info
  const i = o.mode === 'section' ? o.spot : info.i
  o.spot = i
  const meta = $('meta')
  meta.replaceChildren()
  document.querySelector('.profile').style.setProperty('--dot', colors[m.g[o.selected]])
  set('label', label[0].toUpperCase() + label.slice(1))
  set('barcode', 'LN · ' + String(id + 1).padStart(6, '0') + '  /  ' + c.donor[row[1]])
  item(meta, 'Site', c.site[row[2]])
  item(meta, 'Assay', c.method[row[3]])
  item(meta, 'Counts / genes', (row[4] < 0 ? '—' : fmt(row[4])) + ' / ' + fmt(row[5]))
  if (d.study) item(meta, 'Dataset', d.datasets[d.study[id]].slice(0, 8))
  if (row[6] >= 0) item(meta, 'Clone label', 'C' + row[6])
  item(meta, 'XYZ · µm', position.map(Math.round).join(', '))
  if (state !== 'Unspecified') item(meta, 'Source state', state)
  if (d.pt) item(meta, 'RNA pseudotime', fixed(pt, 3))
  if (context !== null) item(meta, 'State proxy', fixed(context, 3))
  set('region', s.names[s.regions[i]])
  set(
    'spot',
    s.barcodes[i] +
      ' · ' +
      fmt(m.density[i]) +
      ' simulated' +
      (i === info.i ? '' : ' · separate from selected cell'),
  )
  $('fields').replaceChildren()
  channels.forEach((k, j) => bar($('fields'), k, m.fields[j][i], 1, signalColors[j]))
  $('fields').title = 'Relative modeled exposures'
  expression()
  const t = m.minute
  set(
    'clock',
    String(Math.floor(t / 60)).padStart(2, '0') + ' h ' + String(t % 60).padStart(2, '0') + ' m',
  )
  const p = $('plot'),
    ctx = p.getContext('2d')
  p.width = p.clientWidth * 2
  p.height = 52
  const length = o.history.length,
    max = Math.max(50, ...o.history.slice(-180).map((r) => r[4]))
  ctx.strokeStyle = '#50dece'
  ctx.lineWidth = 2.5
  ctx.beginPath()
  const start = Math.max(0, length - 180)
  for (let j = start; j < length; j++)
    ctx.lineTo(
      ((j - start) * p.width) / Math.max(20, length - start - 1),
      49 - (o.history[j][4] / max) * 45,
    )
  ctx.stroke()
  set('chartTitle', 'Tracked displacement · ' + Math.round(o.history.at(-1)[4]) + ' µm')
}
function record() {
  const m = o.model,
    q = m.info(o.selected),
    p = q.position
  const start = o.history[0]?.slice(1, 4) ?? p
  o.history.push([
    m.minute,
    ...p,
    Math.hypot(...p.map((x, j) => x - start[j])),
    q.pt,
    q.context,
    s.barcodes[q.i],
    q.region,
    ...m.fields.map((f) => f[q.i]),
  ])
}
function select(h, spot) {
  o.selected = h
  o.spot = spot ?? o.model.spot[h]
  o.history = []
  record()
  inspect()
  redraw()
}
function pause(value = false) {
  running = value
  mark = performance.now()
  $('play').setAttribute('aria-pressed', value)
  $('play').title = value ? 'Pause' : 'Play'
  $('play').setAttribute('aria-label', $('play').title)
}
function init(data = o.model?.data ?? cells, clear = false) {
  const seed = Number($('seed').value)
  if (!Number.isInteger(seed) || seed < 0 || seed > 2147483647)
    throw Error('Use a non-negative 31-bit seed.')
  const donor = clear ? -1 : +$('donor').value,
    site = clear ? -1 : +$('site').value
  const m = new Human(data, {
    seed,
    donor,
    site,
    mixed: $('init').value === 'mixed',
    rate: +$('flow').value,
    crowding: +$('crowd').value,
    taxis: +$('guide').value,
  })
  pause()
  o.model = m
  if (o.color === 'Tracer') o.color = $('color').value = 'cells'
  if (o.layer === 'tracer') o.layer = $('layer').value = 'GC'
  if (clear) {
    $('message').hidden = true
    for (const key of ['donor', 'site']) {
      $(key).replaceChildren()
      option(key, 'All ' + key + 's', -1)
      data.categories[key].forEach((s, j) => option(key, s, j))
    }
    $('expr').replaceChildren()
    if (data.expression) option('expr', 'Measured cell RNA', 'cell')
    option('expr', 'Spatial cluster mean', 'region')
    option('expr', 'Context estimate', 'context')
    option('expr', 'Tabula type mean', 'ref')
    option('expr', 'Pooled Census mean', 'pooled')
  }
  set('atlasTitle', data === cells ? 'Tabula Sapiens v1' : data.collection)
  set(
    'atlasStats',
    fmt(data.rows.length) +
      ' cells · ' +
      data.types.length +
      ' labels · ' +
      data.categories.donor.length +
      ' donors',
  )
  $('restore').hidden = data === cells
  set('total', fmt(m.rows.length))
  o.visible.fill(true)
  dotList($('groups'), m.counts, true)
  let h = m.rows.findIndex(
    (r, h) =>
      data.states[m.type[h]] === 'Naive' &&
      Math.abs(m.xy[3 * h]) < 850 &&
      Math.abs(m.xy[3 * h + 1]) < 1200 &&
      m.xy[3 * h + 2] > 0,
  )
  select(Math.max(h, 0))
}
function loadTransfer(text, example = 'local') {
  const data = transfer(text)
  o.data = data
  o.points = mousePoints(data)
  o.mouseRow = Math.max(
    0,
    data.rows.findIndex((r) => r.match >= 0),
  )
  if (example === 'local' && !$('example').querySelector('[value=local]'))
    option('example', 'Local file', 'local')
  $('example').value = example
  $('orth').replaceChildren()
  data.genes.forEach((i) => option('orth', bridge.mouse[i] + ' → ' + bridge.genes[i], i))
  const target = data.genes.find((j) => bridge.genes[j] === 'MS4A1') ?? data.genes[0]
  $('orth').value = target
  o.orth = target
  o.symbol = bridge.genes[target]
  const counts = groups.map(() => 0)
  for (const r of data.rows) if (r.match >= 0) counts[groups.indexOf(matchGroups[r.match])]++
  dotList($('matched'), counts, false)
  const mapped = counts.reduce((a, b) => a + b, 0)
  set(
    'coverage',
    fmt(data.rows.length) +
      ' rows · ' +
      data.genes.length +
      ' matched genes · ' +
      fmt(data.rows.length - mapped) +
      ' unassigned',
  )
  view.reset()
  mouseInfo()
}
function mouseInfo() {
  const d = o.data,
    r = d.rows[o.mouseRow],
    node = $('selection')
  node.replaceChildren(el('p', r.id))
  if (r.original) item(node, 'Mouse label', r.original)
  if (r.sample) item(node, 'Sample', r.sample)
  if (d.spatial) item(node, 'Source x, y', r.x + ', ' + r.y)
  item(node, 'Detected genes', r.detected + ' / ' + d.genes.length)
  item(node, 'Similarity', fixed(r.score, 3))
  item(node, 'Top margin', fixed(r.margin, 3))
  $('weights').replaceChildren()
  $('humanGenes').replaceChildren()
  if (r.weights) {
    for (const [j, w] of r.weights)
      bar($('weights'), bridge.types[j], w, 1, colors[groups.indexOf(matchGroups[j])])
    const names = d.genes.map((j) => bridge.genes[j])
    bars(
      $('humanGenes'),
      names,
      d.genes.map((g) => estimate(r, g)),
      [o.symbol, ...markerKeys.filter((t) => t !== o.symbol)],
    )
  } else set('weights', 'Unassigned · ' + r.reason)
  set('title', d.spatial ? 'Spatial projection' : 'Single-cell projection')
  set(
    'caption',
    d.spatial ? 'Original mouse coordinates · estimated human RNA' : 'Nearest type × similarity',
  )
  set('hints', 'Click to inspect  ·  Scroll to zoom')
  redraw()
}
function mode(name) {
  if (name === 'transfer') pause()
  o.mode = document.body.dataset.mode = name
  view.reset()
  for (const key of ['volume', 'section', 'transfer'])
    $(key).setAttribute('aria-pressed', key === name)
  if (name === 'transfer') {
    set('subtitle', 'Mouse → human')
    if (!o.data) loadTransfer(visium, 'spatial')
    else mouseInfo()
    return
  }
  const is3 = name === 'volume'
  set('subtitle', is3 ? 'Human · 3D model' : 'Human · Visium V1')
  set('title', is3 ? 'Lymph node' : 'Tissue section')
  set('caption', is3 ? 'Projected cells · modeled depth' : '3,991 spots · 100 µm pitch')
  set(
    'hints',
    is3
      ? 'Drag to rotate  ·  Scroll to zoom  ·  Click a cell'
      : 'Click a spot  ·  Drag to pan  ·  Scroll to zoom',
  )
  o.spot = o.model.spot[o.selected]
  inspect()
  redraw()
}
function step(num) {
  for (let i = 0; i < num; i++) {
    o.model.advance()
    record()
  }
  inspect()
  redraw()
}
function update(t) {
  const delta = t - mark,
    rate = +$('speed').value
  if (running && delta >= 1000 / rate) {
    const num = Math.min(6, Math.floor((delta * rate) / 1000))
    mark = Math.max(t - 500, mark + (1000 * num) / rate)
    step(num)
  }
  if (spin && o.mode === 'volume') {
    view.yaw += 0.006
    redraw()
  }
  requestAnimationFrame(update)
}
$('save').onclick = () => {
  const m = o.model,
    d = m.data,
    c = d.categories
  const lines = [
    [
      'source',
      'dataset_id',
      'index',
      'annotation',
      'group',
      'state',
      'donor',
      'site',
      'assay',
      'library',
      'detected',
      'local_clone',
      'seed',
      'mixed',
      'minute',
      'spot',
      'region',
      'modeled_x_um',
      'modeled_y_um',
      'modeled_z_um',
      'rna_pseudotime',
      'state_proxy',
      'software_credit',
    ],
  ]
  for (let h = 0; h < m.rows.length; h++) {
    const { id, row, label, group, state, i, position, pt, context, region } = m.info(h)
    lines.push([
      d.collection,
      d.study ? d.datasets[d.study[id]] : (d.dataset ?? ''),
      id + 1,
      label,
      group,
      state,
      c.donor[row[1]],
      c.site[row[2]],
      c.method[row[3]],
      row[4] < 0 ? null : row[4],
      row[5],
      row[6] < 0 ? null : row[6],
      m.seed,
      m.mixed,
      m.minute,
      s.barcodes[i],
      region,
      ...position.map((v) => +v.toFixed(2)),
      pt,
      context,
      credit,
    ])
  }
  download('human-cells', csv(lines))
}
function download(name, data) {
  const url = URL.createObjectURL(new Blob([data], { type: 'text/csv;charset=utf-8' }))
  const a = el('a')
  a.download = 'Lymphverve-' + name + '.csv'
  a.href = url
  a.click()
  setTimeout(() => URL.revokeObjectURL(url), 2000)
}
$('export').onclick = () => {
  if (o.mode === 'transfer') return download('mouse-projection', transferCSV(o.data))
  const m = o.model,
    d = m.data
  if (o.mode === 'section') {
    const rows = s.xy.map(([x, y, z], j) => [
      s.barcodes[j],
      x,
      y,
      z,
      s.names[s.regions[j]],
      s.clusters[j],
      m.minute,
      m.density[j],
      ...m.fields.map((f) => f[j]),
      m.tracer[j],
      ...s.abundance[j],
      credit,
    ])
    return download(
      'human-section',
      csv([
        [
          'barcode',
          'x_um',
          'y_um',
          'modeled_half_depth_um',
          'region_label',
          'cluster',
          'minute',
          'model_count',
          ...channels,
          'tracer',
          ...s.types.map((t) => 'q05_' + t),
          'software_credit',
        ],
        ...rows,
      ]),
    )
  }
  const { row, id, label } = m.info(o.selected)
  download(
    'human-track-' + (id + 1),
    csv([
      [
        'cell_index',
        'label',
        'donor',
        'site',
        'seed',
        'mixed',
        'minute',
        'x_um',
        'y_um',
        'z_um',
        'distance_um',
        'rna_pseudotime',
        'state_proxy',
        'spot',
        'region',
        ...channels,
        ...(d.genes ?? []),
        'software_credit',
      ],
      ...o.history.map((r) => [
        id + 1,
        label,
        d.categories.donor[row[1]],
        d.categories.site[row[2]],
        m.seed,
        m.mixed,
        ...r,
        ...(d.expression?.[id] ?? []),
        credit,
      ]),
    ]),
  )
}
for (const name of ['volume', 'section', 'transfer']) $(name).onclick = () => mode(name)
for (const name of ['donor', 'site', 'init', 'seed', 'reset']) {
  $(name)[name === 'reset' ? 'onclick' : 'onchange'] = () => {
    try {
      init()
    } catch (e) {
      notify(e.message)
      if (name === 'seed') $('seed').value = o.model.seed
      else if (['donor', 'site'].includes(name)) {
        $(name === 'donor' ? 'site' : 'donor').value = -1
        init()
      }
    }
  }
}
for (const [key, attr] of [
  ['flow', 'rate'],
  ['crowd', 'crowding'],
  ['guide', 'taxis'],
])
  $(key).oninput = () => {
    const x = +$(key).value
    o.model[attr] = x
    set(key + 'O', fixed(x, 1) + '×')
  }
$('play').onclick = () => pause(!running)
$('step').onclick = () => {
  pause()
  step(1)
}
$('sources').onclick = () => {
  $('methods').showModal()
  pause()
}
$('spin').onclick = () => {
  spin = !spin
  $('spin').setAttribute('aria-pressed', spin)
}
$('fit').onclick = () => {
  view.reset()
  redraw()
}
function zoom(f) {
  view.zoom = Math.min(12, Math.max(0.45, view.zoom * f))
  redraw()
}
$('plus').onclick = () => zoom(1.25)
$('minus').onclick = () => zoom(0.8)
$('all').onclick = () => {
  o.visible.fill(true)
  dotList($('groups'), o.model.counts, true)
  redraw()
}
for (const [id, dir] of [
  ['prev', -1],
  ['next', 1],
])
  $(id).onclick = () => {
    let h = o.selected
    do {
      h = (h + dir + o.model.rows.length) % o.model.rows.length
    } while (!o.visible[o.model.g[h]])
    select(h)
  }
$('pulse').onclick = () => {
  o.model.pulse(o.spot)
  if (o.mode === 'section') o.layer = $('layer').value = 'tracer'
  else o.color = $('color').value = 'Tracer'
  $('geneRow').hidden = true
  redraw()
  notify('Tracer released. Play or step to follow transport.')
}
for (const name of [...channels, 'Pressure', 'Tracer']) option('color', name, name)
for (const [i, g] of s.genes.entries()) option('gene', g, i)
for (const k of ['gene', 'layer', 'color'])
  $(k).onchange = () => {
    o[k] = k === 'gene' ? +$(k).value : $(k).value
    $('geneRow').hidden = o.layer !== 'gene'
    redraw()
  }
$('expr').onchange = expression
$('example').onchange = () => {
  const name = $('example').value
  if (name === 'local') {
    if (localMouse) loadTransfer(localMouse)
    return
  }
  loadTransfer(name === 'sc' ? single : visium, name)
}
$('orth').onchange = () => {
  o.orth = +$('orth').value
  o.symbol = bridge.genes[o.orth]
  mouseInfo()
}
let localMouse
$('restore').onclick = () => init(cells, true)
for (const [btn, input, limit] of [
  ['open', 'file', 200],
  ['mouseFile', 'csv', 40],
]) {
  $(btn).onclick = () => $(input).click()
  $(input).onchange = async () => {
    const f = $(input).files[0]
    if (!f) return
    $(input).value = ''
    pause()
    try {
      if (f.size > limit * 1024 * 1024)
        throw Error('File exceeds ' + limit + ' MiB. Subset the source.')
      const text = await f.text()
      if (input === 'file') {
        init(validate(JSON.parse(text)), true)
        notify('Human cells loaded locally.')
      } else {
        loadTransfer(text)
        localMouse = text
      }
    } catch (e) {
      notify(e.message)
    }
  }
}
let drag
const canvas = $('view')
canvas.onpointerdown = (e) => {
  drag = [e.clientX, e.clientY, 0]
  canvas.setPointerCapture(e.pointerId)
}
canvas.onpointermove = (e) => {
  if (!drag) return
  const x = e.clientX - drag[0],
    y = e.clientY - drag[1]
  drag = [e.clientX, e.clientY, drag[2] + Math.abs(x) + Math.abs(y)]
  if (o.mode === 'volume' && !e.shiftKey) {
    view.yaw += x * 0.008
    view.tilt += y * 0.008
  } else {
    view.pan[0] += x
    view.pan[1] += y
  }
  redraw()
}
canvas.onpointercancel = () => (drag = null)
canvas.onpointerup = (e) => {
  if (!drag) return
  const moved = drag[2]
  drag = null
  if (moved > 5) return
  const j = view.pick(e.offsetX, e.offsetY)
  if (j < 0) return
  if (o.mode === 'volume') select(j)
  else if (o.mode === 'section') {
    const h = o.model.spot.findIndex((i, h) => i === j && o.visible[o.model.g[h]])
    if (h >= 0) select(h, j)
    else {
      o.spot = j
      inspect()
      redraw()
      notify('No visible cell at this spot. The inspector retains the last cell.')
    }
  } else {
    o.mouseRow = j
    mouseInfo()
  }
}
canvas.onwheel = (e) => {
  e.preventDefault()
  zoom(Math.exp(-0.001 * e.deltaY))
}
init(cells, true)
mode('volume')
new ResizeObserver(redraw).observe(canvas)
requestAnimationFrame(update)
