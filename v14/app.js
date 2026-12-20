import { stages, lineages } from '../v16/traffic.js'
const portalColors = ['Sinus access', 'S1P contrast']
import { score, composition } from '../v15/readout.js'
import { anatomyGLB } from '../v15/glb.js'
import { credit } from '../v10/credit.js'
import { LocalNode as Human, paths, readRNA } from '../v15/model.js'
import { chart } from '../v15/chart.js'
import { cells, s, colors, groups, channels, validate, contextProfile } from './model.js'
import { bridge, transfer, matchGroups, estimate, transferCSV } from './transfer.js'
import { View, mousePoints, ramp, programs } from './view.js'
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
  flags: {},
  cut: 100,
  spotRNA: research?.spots,
  spotGene: 0,
  mesh: false,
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
    line.dataset.group = g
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
          select(o.model.rows.findIndex((r, h) => o.model.alive[h] && o.visible[o.model.g[h]]))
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
    { group } = m.info(o.selected),
    i = o.spot
  const kind = $('expr').value
  const h = o.selected,
    j = m.rna[h],
    ref = m.ref
  $('lookup').hidden = kind !== 'cell' || j < 0
  if (!$('lookup').hidden) lookup()
  const programs = {
    GC: 'AICDA RGS13 BCL6 MEF2B S1PR2 GCSAM MKI67 CXCR4 CD83 CD19',
    Tfh: 'CXCR5 PDCD1 ICOS BCL6 CD40LG IL21 SH2D1A MAF',
    Tfr: 'FOXP3 IL2RA CTLA4 TIGIT CXCR5 BCL6 ICOS PDCD1',
    FDC: 'FDCSP CR1 CR2 CXCL13 VCAM1 MFGE8 CLU',
    TRC: 'PDPN CCL19 CCL21 IL7',
    MRC: 'TNFSF11 MADCAM1 ENPP2',
    CRC: 'CXCL12 CXCL14 DCN',
    PRC: 'PI16 CD34 COL15A1 PDGFRA ACTA2',
    FRC: 'PDPN COL1A1 COL3A1 DCN LUM PDGFRA',
  }
  const state = m.info(h).state
  const keys =
    kind === 'cell' && Object.hasOwn(programs, state)
      ? programs[state].split(' ')
      : group === 'B'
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
    if (j < 0) {
      $('rna').replaceChildren()
      set('units', 'No compatible RNA record for this cell.')
      return
    }
    bars($('rna'), ref.genes, ref.expression[j], keys)
    set('units', rnaLabel(m, h) + ' · log1p CP10K · record ' + (j + 1))
  } else if (kind === 'spot') {
    const q = research.spots
    bars(
      $('rna'),
      q.genes,
      q.raw[i].map((x) => Math.log1p((10000 * x) / q.library[i])),
      [q.genes[o.spotGene], ...keys.filter((k) => k !== q.genes[o.spotGene])],
    )
    set('units', '10x Visium · mixed spot · log1p CP10K · ' + fmt(q.library[i]) + ' counts')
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
function rnaLabel(m, h) {
  return m.rna[h] < 0
    ? m.path[h]
      ? 'Modeled · no RNA'
      : 'Unavailable'
    : m.path[h]
      ? 'Arrival template'
      : m.measured
        ? 'Measured RNA'
        : 'RNA proxy'
}
function sought() {
  const query = $('symbol').value.trim()
  const symbols = o.model.ref?.observed?.symbols ?? o.model.ref?.genes ?? []
  return symbols.includes(query) ? query : query.toUpperCase()
}
function lookup() {
  const m = o.model,
    q = m.estimate(o.selected, sought())
  set(
    'values',
    q
      ? (q.observed.count == null ? '' : q.observed.count + ' counts · ') +
          fixed(q.observed.value, 3) +
          ' log1p CP10K · model ' +
          fixed(q.predicted, 3)
      : 'Gene unavailable in this panel.',
  )
}
$('symbol').oninput = () => {
  const q = $('symbol').value.trim().toUpperCase(),
    ref = o.model.ref
  $('matches').replaceChildren()
  const names = ref?.observed?.symbols ?? ref?.genes ?? []
  for (const name of names) {
    if (name.toUpperCase().startsWith(q)) $('matches').append(new Option(name, name))
    if ($('matches').options.length >= 18) break
  }
  lookup()
}
function observation() {
  const m = o.model
  o.comparison = score(m)
  const c = m.counters
  o.series.push([
    m.minute,
    m.active,
    c.entered,
    c.exited,
    c.deaths,
    m.volumeRatio,
    m.stressBulk,
    o.comparison.counts,
    ...o.comparison.values,
    ...[...m.fields, m.il7].map((f) => f.reduce((a, b) => a + b, 0) / f.length),
    m.physiology?.divisions ?? 0,
    m.physiology?.Q ?? null,
    m.physiology?.A ?? null,
    m.physiology?.blood ?? null,
    credit,
  ])
}
$('course').onclick = () =>
  download(
    'tissue',
    csv([
      [
        'minute',
        'agents',
        'in',
        'out',
        'loss',
        'relative_volume',
        'relative_stress',
        'GC_like',
        'B_fraction_r',
        'T_fraction_r',
        'GC_fraction_r',
        ...channels,
        'IL7',
        'local_divisions',
        'blood_uL_min',
        'HEV_mm2',
        'blood_per_uL',
        'software_credit',
      ],
      ...o.series,
    ]),
  )
function totals() {
  const m = o.model,
    c = m.counters
  set('total', fmt(m.active))
  const results = $('compare')
  results.replaceChildren()
  composition.forEach((name, j) =>
    item(results, name, fixed(o.series[0][8 + j], 3) + ' → ' + fixed(o.comparison.values[j], 3)),
  )
  item(results, 'GC-like agents', fmt(o.comparison.counts))
  if (m.traffic) {
    const stats = $('stages'),
      groups = $('exitGroups')
    stats.replaceChildren()
    if (m.physiology) {
      const p = m.physiology,
        box = $('flowStats')
      box.replaceChildren()
      item(box, 'HEV surface', fixed(p.A) + ' mm²')
      item(box, 'Perfusion', fixed(p.Q) + ' µL/min')
      item(box, 'Wall encounter', fixed(100 * p.wall, 1) + '%')
      item(box, 'Blood passes', fmt(p.delivered.reduce((a, b) => a + b, 0)))
      item(box, 'Local divisions', fmt(p.divisions))
      item(box, 'GC-like exits', fmt(p.gcExit))
      item(box, 'GC selection losses', fmt(p.gcLoss))
      item(stats, 'Blood passes', fmt(p.delivered.reduce((a, b) => a + b, 0)))
    }
    groups.replaceChildren()
    for (const [name, k] of [
      ['HEV candidates', 'presented'],
      ['Rolling', 'rolled'],
      ['HEV entries', 'arrested'],
      ['Probes', 'probes'],
      ['Withdrawals', 'withdrawn'],
      ['Crossings', 'crossed'],
      ['Returns', 'returned'],
      ['Flow captures', 'drained'],
    ]) {
      if (k === 'rolled' && m.traffic.legacyEntry) continue
      item(stats, name, fmt(m.traffic.events.reduce((s, v) => s + v[k], 0)))
    }
    m.traffic.events.forEach((e, k) => {
      const r = el('span', lineages[k])
      r.append(el('b', fmt(e.drained)))
      groups.append(r)
    })
  }
  set('volumeNow', fixed(m.volumeRatio, 4) + '×')
  set('stressNow', fixed(m.stressBulk, 4))
  set('stateNow', m.free ? 'Initial priors released' : 'Reference fields retained')
  if (o.mode === 'volume')
    set(
      'caption',
      m.whole
        ? 'Modeled anatomy · ' + fixed(8.64 * m.scale) + ' mm long'
        : m.active < 2000
          ? 'Modeled depth · B/T spot backdrop'
          : 'Projected cells · modeled depth',
    )
  const delta = m.active - m.initial
  set('net', (delta > 0 ? '+' : '') + fmt(delta))
  set('incoming', fmt(c.entered))
  set('outgoing', fmt(c.exited))
  set('lost', fmt(c.deaths))
  set('links', fmt(m.domain.edges.length - m.mesh.inactive))
  set(
    'meshInfo',
    fmt(m.mesh.renewed) + ' restored · ' + fmt(m.mesh.retired) + ' retired · inferred tissue links',
  )
  $('routes').replaceChildren()
  for (let j = 1; j < 6; j++) item($('routes'), paths[j], fmt(c.byPath[j]))
  if (m.physiology) item($('routes'), 'Local divisions', fmt(m.physiology.divisions))
  else item($('routes'), 'HEV multiplier', fixed(m.entryScale, 3) + '×')
  item($('routes'), 'DC contacts', fmt(c.contacts))
  const buttons = $('groups').children
  if (buttons.length !== m.counts.filter(Boolean).length) dotList($('groups'), m.counts, true)
  else
    for (const row of buttons) row.querySelector('b').textContent = fmt(m.counts[row.dataset.group])
}
function inspect() {
  totals()
  const m = o.model,
    d = m.data,
    c = d.categories,
    info = m.info(o.selected)
  const { row, label, position, context, id, state } = info
  const i = o.mode === 'section' ? o.spot : info.i
  o.spot = i
  const meta = $('meta')
  meta.replaceChildren()
  document.querySelector('.profile').style.setProperty('--dot', colors[m.g[o.selected]])
  set('label', label[0].toUpperCase() + label.slice(1))
  const h = o.selected
  set(
    'barcode',
    'Agent ' +
      (h + 1) +
      (id === null ? ' · modeled' : ' · record ' + (id + 1) + ' / ' + c.donor[row[1]]),
  )
  if (info.h5adRow !== null) item(meta, 'H5AD row · zero-based', fmt(info.h5adRow))
  item(meta, 'Origin model', info.source)
  if (!m.alive[h]) item(meta, 'Left sample', m.end[h] + ' min')
  if (m.minutesBound[h]) item(meta, 'DC contact', m.minutesBound[h] + ' min')
  if (id !== null) {
    item(meta, 'Site', c.site[row[2]])
    item(meta, 'Assay', c.method[row[3]])
    item(meta, 'Counts / genes', (row[4] < 0 ? '—' : fmt(row[4])) + ' / ' + fmt(row[5]))
    if (d.study) item(meta, 'Dataset', d.datasets[d.study[id]].slice(0, 8))
    if (row[6] >= 0) item(meta, 'Clone label', 'C' + row[6])
  }
  item(meta, 'XYZ · µm', position.map(Math.round).join(', '))
  if (state !== 'Unspecified') item(meta, 'Source state', state)
  if (m.ref)
    item(meta, 'RNA source', rnaLabel(m, h) + (info.refId < 0 ? '' : ' #' + (info.refId + 1)))
  $('stateCard').hidden = info.rnaPt === null
  if (info.rnaPt !== null) {
    set('stateLabel', 'RNA pseudotime ' + fixed(info.rnaPt, 3) + ' → ' + fixed(info.estimatedPt, 3))
    $('anchor').style.left = info.rnaPt * 100 + '%'
    $('response').style.left = info.estimatedPt * 100 + '%'
    const sd = m.ref.uncertainty?.[info.refId]
    set('stateHint', 'Reference → model' + (sd == null ? '' : ' · root SD ' + fixed(sd, 3)))
  } else if (m.ref) item(meta, 'RNA pseudotime', 'Unavailable')
  if (context !== null) item(meta, 'Ref. context', fixed(context, 3))
  if (m.whole) {
    item(meta, '3D location', info.region)
    item(
      meta,
      'Voxel to HEV / sinus · µm',
      Math.round(m.domain.hevDistance[info.i] * m.scale) +
        ' / ' +
        Math.round(m.domain.sinusDistance[info.i] * m.scale),
    )
  }
  if (m.traffic && (m.g[h] <= 4 || m.g[h] === 6)) {
    item(meta, 'Exit stage', stages[m.stage[h]])
    item(meta, 'Sinus access', fixed(m.traffic.access[info.i], 3))
    item(meta, 'S1P contrast', fixed(m.traffic.contrast[info.i], 3))
    item(meta, 'S1PR1 response', fixed(m.traffic.competence(m, h), 3))
    if (m.physiology) {
      const p = m.physiology,
        state = m.profile(h)?.state ?? m.data.states[m.type[h]]
      item(meta, 'FDC / TRC', fixed(p.x.fdc[i]) + ' / ' + fixed(p.x.trc[i]))
      item(meta, 'Local Tfh support', fixed(p.help(m, i), 3))
      item(meta, 'S1PR2 restraint', fixed(p.restraint(m, i, state, h), 3))
    }
    item(
      meta,
      'First probe',
      m.firstProbe[h] ? m.firstProbe[h] - m.birth[h] + ' min after start/entry' : 'Pending',
    )
  }
  set('region', m.whole ? 'Reference · ' + s.names[s.regions[i]] : s.names[s.regions[i]])
  set(
    'spot',
    (m.whole ? 'Voxel ' + (i + 1) + ' ↔ ' : '') +
      s.barcodes[i] +
      ' · ' +
      fmt(m.density[i]) +
      ' simulated' +
      (i === info.i ? '' : ' · separate from selected cell'),
  )
  $('fields').replaceChildren()
  channels.forEach((k, j) => bar($('fields'), k, m.fields[j][i], 1, signalColors[j]))
  bar($('fields'), 'IL-7', m.il7[i], 1, '#82e393')
  if (o.layer === 'spot' && o.mode === 'section')
    item(
      $('fields'),
      research.spots.genes[o.spotGene],
      research.spots.raw[i][o.spotGene] + ' counts',
    )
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
    q.rnaPt,
    q.estimatedPt,
    q.context,
    s.barcodes[q.i],
    q.region,
    ...m.fields.map((f) => f[q.i]),
    m.il7[q.i],
    m.signal[o.selected],
    m.minutesBound[o.selected],
    m.pred[o.selected] < 0 ? null : m.pred[o.selected] + 1,
    m.mix(o.selected),
    m.volumeRatio,
  ])
}
function select(h, spot) {
  if (h < 0) return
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
  const fixedSources = $('priorMode').value === 'fixed'
  $('trafficMode').querySelector('[value=human]').disabled = fixedSources
  if (fixedSources && $('trafficMode').value === 'human') $('trafficMode').value = 'reference'
  const m = new Human(data, {
    physiology: $('geometry').value === 'whole' && $('trafficMode').value === 'human',
    blood: +$('alc').value,
    parallel: +$('bundles').value,
    area: +$('wall').value,
    bloodFlow: +$('perfusion').value,
    s1pr2: +$('restraint').value,
    tfh: +$('helper').value,
    stromal: $('subtypes').checked,
    depot: Number($('depot').checked),
    traffic: $('geometry').value === 'whole' && $('trafficMode').value !== 'legacy',
    sharedLEC: $('trafficMode').value === 'sharedLEC',
    legacyEntry: $('trafficMode').value === 'oldEntry',
    cortical: +$('cortical').value,
    receptor: +$('receptor').value,
    pnad: +$('pnad').value,
    lipid: +$('lipid').value,
    whole: $('geometry').value === 'whole',
    free: $('priorMode').value !== 'fixed',
    compliant: $('priorMode').value !== 'rigid',
    seed,
    reference: null,
    uniqueRows: true,
    open: $('boundary').checked,
    dynamic: $('dynamic').checked,
    inflow: +$('supply').value,
    outflow: +$('egress').value,
    stimulation: +$('cue').value,
    donor,
    site,
    mixed: $('init').value === 'mixed',
    rate: +$('flow').value,
    crowding: +$('crowd').value,
    taxis: +$('guide').value,
  })
  pause()
  o.model = m
  o.series = []
  observation()
  $('anatomy').hidden = !m.whole
  $('trafficPanel').hidden = !m.traffic
  $('maintenance').hidden = !m.physiology
  $('programNote').textContent =
    'Vessel count and checkboxes restart the run. ' +
    (o.comparison.counts ? 'GC-like profiles present.' : 'No GC-like profiles in this sample.')
  for (const v of $('color').options) if (programs[v.value]) v.disabled = !m.physiology
  if (!m.physiology && programs[o.color]) o.color = $('color').value = 'cells'
  $('pnadRow').hidden = !!m.traffic?.legacyEntry
  for (const v of $('color').options) if (portalColors.includes(v.value)) v.disabled = !m.traffic
  if (!m.traffic && portalColors.includes(o.color)) o.color = $('color').value = 'cells'
  $('trajectory').hidden = !m.ref?.links?.length
  if (clear) {
    $('cohort').value = data === cells ? 'tabula' : data === research?.cells ? 'measured' : 'local'
    o.mesh = $('mesh').checked = m.initial < 2000
    o.flags.texture = $('texture').checked = !data.direct
  }
  if (!m.ref && o.color === 'Pseudotime') o.color = $('color').value = 'cells'
  $('color').querySelector('[value=Pseudotime]').disabled = !m.ref
  if (o.mode === 'section' && o.layer === 'spot') $('expr').value = 'spot'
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
    if (m.ref) option('expr', data.direct ? 'Measured cell RNA' : 'Legacy cell RNA', 'cell')
    if (research) option('expr', 'Measured Visium spot', 'spot')
    option('expr', 'Spatial cluster mean', 'region')
    option('expr', 'Context estimate', 'context')
    option('expr', 'Tabula type mean', 'ref')
    option('expr', 'Pooled Census mean', 'pooled')
  }
  set('atlasTitle', data === cells ? 'Tabula Sapiens v1 · metadata only' : data.collection)
  set(
    'atlasStats',
    fmt(data.rows.length) +
      ' cells · ' +
      data.types.length +
      ' labels · ' +
      data.categories.donor.length +
      ' donors',
  )
  const coverage = $('rnaCoverage')
  coverage.replaceChildren()
  if (data.direct) {
    const labels = ['GC', 'Tfh', 'Tfr', 'FDC', 'TRC', 'MRC', 'CRC', 'PRC', 'FRC']
    const counts = new Map(labels.map((k) => [k, 0]))
    let ordered = 0
    for (let h = 0; h < m.initial; h++) {
      const a = m.profile(h)
      if (counts.has(a.state)) counts.set(a.state, counts.get(a.state) + 1)
      if (a.pt !== null) ordered++
    }
    coverage.append(
      el('div', fmt(m.initial) + ' distinct starting rows · ' + fmt(ordered) + ' ordered'),
    )
    coverage.append(el('div', labels.map((k) => k + ' ' + fmt(counts.get(k))).join(' · ')))
    coverage.append(el('div', 'Initial labels only. Zero means no annotation.'))
    if (data.source === 'pilot')
      coverage.append(el('div', 'Stratified pilot · unsuitable for tissue-scale inference.'))
  } else if (data === cells)
    coverage.append(el('div', 'No per-cell RNA. Load cohort.json for a measured run.'))
  else coverage.append(el('div', 'Legacy import · row provenance unverified.'))
  $('restore').hidden = !data.expression || data === research?.cells
  set('total', fmt(m.rows.length))
  o.visible.fill(true)
  dotList($('groups'), m.counts, true)
  let h = m.rows.findIndex(
    (r, h) =>
      data.states[m.type[h]] === 'Naive' &&
      (m.profile(h)?.pt != null || !m.ref) &&
      Math.abs(m.xy[3 * h]) < 850 &&
      Math.abs(m.xy[3 * h + 1]) < 1200 &&
      m.xy[3 * h + 2] > 0,
  )
  if (h < 0) h = m.rows.findIndex((_, h) => m.profile(h)?.pt != null)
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
  if (is3 && $('expr').value === 'spot' && o.model.ref) $('expr').value = 'cell'
  if (!is3 && o.layer === 'spot') $('expr').value = 'spot'
  set('subtitle', is3 ? 'Human · 3D model' : 'Human · Visium V1')
  set('title', is3 ? 'Lymph node' : 'Tissue section')
  if (!is3) set('caption', '3,991 spots · 100 µm pitch')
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
    observation()
    if (o.model.alive[o.selected] || o.model.end[o.selected] === o.model.minute) record()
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
const geneColumns = ['query_gene', 'anchor_counts', 'anchor_log1p_cp10k', 'model_log1p_cp10k']
function geneReport(m) {
  const name = sought(),
    cache = new Map()
  function get(id) {
    if (!cache.has(id)) cache.set(id, readRNA(m.ref, id, name))
    return cache.get(id)
  }
  return (h, next, w) => {
    const a = get(m.rna[h]),
      b = get(next)
    return [
      name,
      a?.count ?? null,
      a?.value ?? null,
      a && b ? a.value + (b.value - a.value) * w : null,
    ]
  }
}
$('save').onclick = () => {
  const m = o.model,
    d = m.data,
    c = d.categories
  const query = geneReport(m)
  const lines = [
    [
      'source',
      'dataset_id',
      'index',
      'h5ad_row_zero_based',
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
      'agent',
      'entry_minute',
      'entry_hypothesis',
      'rna_basis',
      'rna_record',
      'rna_pseudotime',
      'estimated_pseudotime',
      'dc_contact_min',
      'signal',
      'state_proxy',
      'geometry',
      'prior_mode',
      'relative_volume',
      'traffic',
      'stage',
      'first_probe_min',
      'access',
      'S1P_contrast',
      ...geneColumns,
      'software_credit',
    ],
  ]
  for (let h = 0; h < m.rows.length; h++) {
    if (!m.alive[h]) continue
    const { id, row, label, group, state, i, position, rnaPt, estimatedPt, context, region } =
      m.info(h)
    lines.push([
      d.collection,
      d.study && id !== null ? d.datasets[d.study[id]] : (d.dataset ?? ''),
      id === null ? null : id + 1,
      d.sourceRows?.[id] ?? null,
      label,
      group,
      state,
      c.donor[row[1]],
      c.site[row[2]],
      c.method[row[3]],
      row[4] < 0 ? null : row[4],
      row[5] < 0 ? null : row[5],
      row[6] < 0 ? null : row[6],
      m.seed,
      m.mixed,
      m.minute,
      s.barcodes[i],
      region,
      ...position.map((v) => +v.toFixed(2)),
      h + 1,
      m.birth[h],
      paths[m.path[h]],
      rnaLabel(m, h),
      m.rna[h] < 0 ? null : m.rna[h] + 1,
      rnaPt,
      estimatedPt,
      m.minutesBound[h],
      m.signal[h],
      context,
      m.whole ? 'whole' : 'section',
      m.whole ? $('priorMode').value : 'fixed',
      m.volumeRatio,
      m.traffic ? $('trafficMode').value : 'legacy',
      m.traffic ? stages[m.stage[h]] : null,
      m.firstProbe[h] || null,
      m.traffic?.access[i] ?? null,
      m.traffic?.contrast[i] ?? null,
      ...query(h, m.pred[h], m.mix(h)),
      credit,
    ])
  }
  download('human-cells', csv(lines))
}
function download(name, data, ext = 'csv', mime = 'text/csv;charset=utf-8') {
  const url = URL.createObjectURL(new Blob([data], { type: mime }))
  const a = el('a')
  a.download = 'Lymphverve-' + name + '.' + ext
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
      m.il7[j],
      m.mesh.strain[j],
      m.mesh.fluid.pressure[j],
      m.mesh.fluid.amplitude[j],
      ...(research ? [research.spots.library[j], ...research.spots.raw[j]] : []),
      m.whole ? 'whole' : 'section',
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
          'IL7_model',
          'strain',
          'pressure',
          'pulse_amplitude',
          ...(research ? ['library', ...research.spots.genes.map((k) => 'counts_' + k)] : []),
          'geometry',
          'tracer',
          ...s.types.map((t) => 'q05_' + t),
          'software_credit',
        ],
        ...rows,
      ]),
    )
  }
  const { row, id, label } = m.info(o.selected)
  const query = geneReport(m)
  download(
    'human-track-' + (o.selected + 1),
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
        'estimated_pseudotime',
        'state_proxy',
        'spot',
        'region',
        ...channels,
        'IL7_model',
        'signal',
        'dc_contact_min',
        'neighbor_record',
        'neighbor_weight',
        'relative_volume',
        'agent',
        'entry_hypothesis',
        'rna_basis',
        'rna_record',
        'geometry',
        ...geneColumns,
        ...(m.rna[o.selected] < 0 ? [] : m.ref.genes.map((k) => 'anchor_' + k)),
        'software_credit',
      ],
      ...o.history.map((r) => [
        id === null ? null : id + 1,
        label,
        d.categories.donor[row[1]],
        d.categories.site[row[2]],
        m.seed,
        m.mixed,
        ...r,
        o.selected + 1,
        paths[m.path[o.selected]],
        rnaLabel(m, o.selected),
        m.rna[o.selected] < 0 ? null : m.rna[o.selected] + 1,
        m.whole ? 'whole' : 'section',
        ...query(o.selected, (r.at(-3) ?? 0) - 1, r.at(-2)),
        ...(m.ref?.expression[m.rna[o.selected]] ?? []),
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
  ['supply', 'inflow'],
  ['egress', 'outflow'],
  ['cue', 'stimulation'],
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
    for (let n = 0; n < o.model.rows.length; n++) {
      h = (h + dir + o.model.rows.length) % o.model.rows.length
      if (o.model.alive[h] && o.visible[o.model.g[h]]) return select(h)
    }
    notify('No visible resident cells.')
  }
$('pulse').onclick = () => {
  o.model.pulse(o.spot)
  if (o.mode === 'section') o.layer = $('layer').value = 'tracer'
  else o.color = $('color').value = 'Tracer'
  $('geneRow').hidden = $('spotGeneRow').hidden = true
  redraw()
  notify('Tracer released. Play or step to follow transport.')
}
for (const name of [
  ...composition,
  ...portalColors,
  ...Object.keys(programs),
  'Pseudotime',
  ...channels,
  'IL-7',
  'Pressure',
  'Tracer',
])
  option('color', name, name)
for (const [i, g] of s.genes.entries()) option('gene', g, i)
if (research) {
  option('cohort', 'Pilot · 225 RNA rows', 'measured')
  option('layer', 'Spot RNA · 10x', 'spot')
  const genes = research.spots.genes
  for (const name of genes.slice().sort()) option('spotGene', name, genes.indexOf(name))
  o.spotGene = genes.indexOf('CXCL13')
  $('spotGene').value = o.spotGene
}
for (const k of ['gene', 'layer', 'color', 'spotGene'])
  $(k).onchange = () => {
    o[k] = ['gene', 'spotGene'].includes(k) ? +$(k).value : $(k).value
    $('geneRow').hidden = o.layer !== 'gene'
    $('spotGeneRow').hidden = o.layer !== 'spot'
    if (o.mode === 'section' && o.layer === 'spot') $('expr').value = 'spot'
    inspect()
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
for (const flag of [
  'capsule',
  'sinuses',
  'blood',
  'portals',
  'agents',
  'texture',
  'arrows',
  'labels',
]) {
  o.flags[flag] = $(flag).checked
  $(flag).onchange = () => {
    o.flags[flag] = $(flag).checked
    redraw()
  }
}
$('portalSave').onclick = () => {
  const m = o.model,
    t = m.traffic
  const keys = Object.keys(t.events[0])
  download(
    'sinus-traffic-' + m.minute + 'min',
    csv([
      [
        'minute',
        'seed',
        'scenario',
        'lineage',
        'cortical_area',
        'S1P_source',
        'S1PR1',
        'PNAd',
        'supply',
        'capture',
        'flow',
        'blood_per_uL',
        'blood_uL_min',
        'HEV_mm2',
        'wall_probability',
        'blood_passes',
        'S1PR2',
        'Tfh',
        'stromal_secretion',
        'initial_depot',
        'vessels_per_path',
        'cell_equivalents_per_agent',
        'HEV_area_factor',
        'blood_speed_factor',
        ...keys,
        'software_credit',
      ],
      ...t.events.map((e, k) => [
        m.minute,
        m.seed,
        $('trafficMode').value,
        lineages[k],
        t.density,
        t.source,
        t.receptor,
        t.legacyEntry ? null : t.pnad,
        m.inflow,
        m.outflow,
        m.rate,
        ...[
          m.physiology?.blood,
          m.physiology?.Q,
          m.physiology?.A,
          m.physiology?.wall,
          m.physiology?.delivered[k],
          m.physiology?.s1pr2,
          m.physiology?.tfh,
          m.physiology?.stromal,
          m.physiology?.depot,
          m.physiology?.parallel,
          m.physiology?.weight,
          m.physiology?.area,
          m.physiology?.bloodFlow,
        ].map((v) => v ?? null),
        ...keys.map((x) => e[x]),
        credit,
      ]),
    ]),
  )
}
for (const [id, property] of [
  ['cortical', 'density'],
  ['lipid', 'source'],
  ['receptor', 'receptor'],
  ['pnad', 'pnad'],
]) {
  $(id).oninput = () => {
    const m = o.model
    if (!m.traffic) return
    const v = +$(id).value
    m.traffic[property] = v
    m.traffic.update(m)
    set(id + 'O', fixed(v, 1) + '×')
    redraw()
    inspect()
  }
}
for (const [id, key] of [
  ['alc', 'blood'],
  ['wall', 'area'],
  ['perfusion', 'bloodFlow'],
  ['restraint', 's1pr2'],
  ['helper', 'tfh'],
]) {
  $(id).oninput = () => {
    const m = o.model,
      p = m.physiology
    if (!p) return
    p[key] = +$(id).value
    p.updateFlow(m)
    set(id + 'O', id === 'alc' ? fmt(p[key]) : fixed(p[key], 1) + '×')
    totals()
    inspect()
    redraw()
  }
}
$('programSave').onclick = () => {
  const m = o.model,
    p = m.physiology
  if (!p) return
  const keys = Object.keys(p.x)
  const lines = [
    [
      'minute',
      'seed',
      'voxel_id',
      'projected_barcode',
      'x_um',
      'y_um',
      'z_um',
      'agents',
      'B_plus_plasma_fraction',
      'T_fraction',
      'GC_like_fraction',
      ...keys.map((k) => k + '_relative'),
      'depot_relative',
      'local_help_relative',
      'software_credit',
    ],
  ]
  m.domain.xy.forEach((xyz, i) =>
    lines.push([
      m.minute,
      m.seed,
      i + 1,
      s.barcodes[i],
      ...xyz.map((v) => v * m.scale),
      m.density[i],
      ...o.comparison.fields.map((f) => f[i]),
      ...keys.map((k) => p.x[k][i]),
      p.store[i],
      p.help(m, i),
      credit,
    ]),
  )
  download('tissue-programs-' + m.minute + 'min', csv(lines))
}
for (const id of ['subtypes', 'depot', 'bundles'])
  $(id).onchange = () => {
    init()
    notify('Maintenance scenario restarted.')
  }
$('trafficMode').onchange = () => {
  init()
  notify('Traffic model changed. Simulation restarted.')
}
$('priorMode').onchange = () => {
  init()
  notify('Tissue feedback changed. Simulation restarted.')
}
$('geometry').onchange = () => {
  view.reset()
  init()
  notify('Geometry changed. Simulation restarted.')
}
$('cut').oninput = () => {
  o.cut = +$('cut').value
  set('cutO', o.cut === 100 ? 'Off' : fixed(0.054 * o.cut, 1) + ' mm')
  redraw()
}
$('saveGlb').onclick = () => {
  pause()
  download('whole-node-' + o.model.minute + 'min', anatomyGLB(o.model), 'glb', 'model/gltf-binary')
}
$('geometryExport').onclick = () => {
  const m = o.model,
    g = m.domain
  const lines = [
    [
      'kind',
      'id',
      'point',
      'x_um',
      'y_um',
      'z_um',
      'radius_um',
      'spot',
      'pressure',
      'mean_edge_flux',
      'enabled',
      'link_weight',
      'software_credit',
    ],
  ]
  g.lines.forEach((l, i) =>
    l.p.forEach((p, j) =>
      lines.push([
        l.kind,
        i + 1,
        j + 1,
        ...p.map((x) => x * m.scale),
        l.r * m.scale,
        null,
        null,
        null,
        null,
        null,
        credit,
      ]),
    ),
  )
  g.xy.forEach((p, i) =>
    lines.push([
      'voxel',
      i + 1,
      0,
      ...p.map((x) => x * m.scale),
      null,
      s.barcodes[i],
      g.fluid.pressure[i],
      null,
      null,
      null,
      credit,
    ]),
  )
  g.edges.forEach(([i, j], e) => {
    for (const k of [i, j])
      lines.push([
        'FRC link',
        e + 1,
        k + 1,
        ...g.xy[k].map((x, d) => (x + m.mesh.displacement[d][k]) * m.scale),
        null,
        s.barcodes[k],
        null,
        ((g.fluid.forward[e] - g.fluid.back[e]) * m.rate * (m.mesh.perfusion ?? 1)) / m.scale ** 2,
        m.mesh.enabled[e],
        m.mesh.weight[e],
        credit,
      ])
  })
  download('whole-node-' + m.minute + 'min', csv(lines))
}
let localCells
$('cohort').onchange = () =>
  init(
    $('cohort').value === 'measured'
      ? research.cells
      : $('cohort').value === 'local'
        ? localCells
        : cells,
    true,
  )
$('boundary').onchange = () => (o.model.open = $('boundary').checked)
$('dynamic').onchange = () => (o.model.mesh.dynamic = $('dynamic').checked)
$('mesh').onchange = () => {
  o.mesh = $('mesh').checked
  redraw()
}
$('ledger').onclick = () =>
  download(
    'exchange',
    csv([
      ['minute', 'agent', 'event', 'route', 'group', 'spot', 'record', 'software_credit'],
      ...o.model.log.map((a) => [...a, credit]),
    ]),
  )
$('trajectory').onclick = () => {
  pause()
  chart(o.model, o.selected, select, sought())
}
let localMouse
$('restore').onclick = () => init(cells, true)
for (const [btn, input, limit] of [
  ['open', 'file', 450],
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
        const data = validate(JSON.parse(text))
        delete data.observed
        if (!data.direct)
          for (const key of ['links', 'uncertainty', 'spatialTypes']) delete data[key]
        if (!localCells) option('cohort', 'Local human RNA', 'local')
        localCells = data
        init(data, true)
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
    const h = o.model.spot.findIndex(
      (i, h) => i === j && o.model.alive[h] && o.visible[o.model.g[h]],
    )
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
init(research?.cells ?? cells, true)
mode('volume')
new ResizeObserver(redraw).observe(canvas)
requestAnimationFrame(update)
