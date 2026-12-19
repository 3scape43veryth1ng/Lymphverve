import { credit } from '../v10/credit.js'
import { sources8, offerVolume } from '../atlas/ui.js'
import { icons, $, $$, format, toast, save, jsonOut, table, pct } from '../atlas/utils.js'
import { csv } from '../atlas/data.js'
import { parameters, ranges } from './engine.js'
import { grid8 as g, colors8, titles, kinds } from './anatomy.js'
import { Scene } from './scene.js'
import { adapt, gridRows, columns } from './frame.js'
import { laboratory } from './lab.js'
const aliases = { access: 'HEV path', shuffle: 'Reassign B/T', uniform: 'Random' }
const split = (k, v) => '<div class="split8"><span>' + k + '</span><output>' + v + '</output></div>'
const fill = (id, rows) => ($(id).innerHTML = rows.map((q) => split(...q)).join(''))
const clock = (x) =>
  [Math.floor(x / 3600), Math.floor(x / 60) % 60, x % 60].map((n) => ('0' + n).slice(-2)).join(':')
const signals = ['ERK1/2', 'AKT', 'NF-κB', 'Proximal signal']
const inks = ['#55ecdd', '#aa91ff', '#ffca73', '#74aaff']
let exportPending = false,
  recorded = false,
  records,
  saved,
  chosenLive,
  frame,
  chosen,
  worker,
  playing = false,
  recipe = null,
  extRef = {},
  page = 'organ',
  bank = [],
  means = [],
  last = -1
const send = (op, extra = {}) => worker?.postMessage({ op, ...extra })
const go = (tab) => document.querySelector('[data-tab="' + tab + '"]').click()
const scene = new Scene($('canvas8'), pick)
new ResizeObserver(() => scene.paint()).observe(scene.el)
const mol = laboratory(() => ({ chosen, frame, extRef: recorded ? {} : extRef }))
if (typeof __NETWORK_BUILD__ === 'undefined' || !__NETWORK_BUILD__)
  require('./report.js').report(viewRecord)
else
  for (const button of $$('[data-tab]')) {
    button.onclick = () => {
      for (const item of $$('[data-tab]')) {
        const on = item === button
        item.classList.toggle('sel', on)
        $(item.dataset.tab).hidden = !on
      }
      window.scrollTo(0, 0)
    }
  }
const views = {
  shell: 'Capsule',
  sinus: 'Lymphatic sinuses',
  blood: 'Blood vessels · HEV',
  frc: 'FRC network',
  flow: 'Flow tracers',
  labels: 'Labels',
  track: 'Cell trajectory',
}
const dashboard = globalThis.lymphDashboard?.({ send, run, scene, scale })
if (dashboard) {
  views.lec = 'LEC · PROX1'
  scene.flags.lec = false
}
const initialFlags = { ...scene.flags }
for (const [k, title] of Object.entries(views)) {
  const el = document.createElement('label')
  el.className = 'split8'
  el.innerHTML = title + '<input type="checkbox" id="layer8' + k + '">'
  const input = el.querySelector('input')
  input.checked = scene.flags[k]
  input.onchange = () => {
    scene.flags[k] = input.checked
    if (k === 'track') scene.trail = []
    scene.paint()
  }
  $('layers8').append(el)
}
const config = {}
const controls = {
  dp: ['Pressure drop', 'mPa', 1],
  mu: ['Viscosity', 'mPa·s', 0.05],
  k: ['Permeability', 'µm²', 0.2],
  diff: ['Diffusion'],
  noise: ['Brownian motion'],
  absorb: ['Blood uptake'],
  adh: ['Cell adhesion'],
  elastic: ['FRC · capsule strain'],
  guidance: ['Fiber guidance'],
  source: ['Secretion'],
  taxis: ['Chemotaxis'],
  entry: ['HEV entry'],
  exit: ['Sinus exit'],
  feedback: ['B–stroma feedback'],
  kinase: ['Kinase RNA weight'],
}
for (const [k, [name, unit = '×', step = 0.05]] of Object.entries(controls)) {
  const group = document.createElement('div')
  group.innerHTML =
    '<label class="split8" for="set8' +
    k +
    '">' +
    name +
    '<output></output></label><input id="set8' +
    k +
    '" type="range">'
  const a = group.lastChild
  ;[a.min, a.max] = ranges[k]
  a.step = step
  a.value = parameters[k]
  a.oninput = () => {
    config[k] = +a.value
    group.querySelector('output').textContent = format(+a.value) + ' ' + unit
  }
  a.oninput()
  a.onchange = () => {
    a.oninput()
    send('set', { k, v: +a.value })
  }
  $(['dp', 'mu', 'k', 'diff', 'noise'].includes(k) ? 'controls8' : 'more8').append(group)
}
$('zero8').onclick = () => {
  for (const k in controls) {
    const e = $('set8' + k)
    if (+e.value !== parameters[k]) {
      e.value = parameters[k]
      e.onchange()
    }
  }
}
$('cut8').oninput = () => {
  scene.cut = +$('cut8').value
  $('cutTxt').textContent = Math.round(((1 - scene.cut) / 1.8) * 100) + '%'
  scene.paint()
}
for (const [i, name] of [
  'T cells',
  'B cells',
  'Dendritic cells',
  'Macrophages',
  'FRCs',
].entries()) {
  const el = document.createElement('button')
  el.className = 'split8'
  el.title = name + ' Toggle layer'
  el.setAttribute('aria-pressed', true)
  el.innerHTML =
    '<i style="color:' + colors8[i] + '"></i>' + name + '<output id="n8' + i + '"></output>'
  el.onclick = () => {
    el.setAttribute('aria-pressed', (scene.visible[i] = !scene.visible[i]))
    scene.paint()
  }
  $('counts8').append(el)
}
$('defaults8').onclick = () => {
  for (const k in views) {
    const el = $('layer8' + k)
    el.checked = scene.flags[k] = initialFlags[k]
  }
  for (const [i, b] of $$('#counts8 button').entries())
    b.setAttribute('aria-pressed', (scene.visible[i] = true))
  $('cut8').value = 1
  $('cut8').oninput()
  scene.trail = []
  scene.reset()
  document.querySelector('[data-paint=cell]').click()
}
function scale() {
  const mode = scene.mode
  $('scale8').hidden = mode === 'cell' || mode === 'anatomy'
  if ($('scale8').hidden || !frame) return
  if (mode === 'signal' && frame.signalField) {
    $('max8').textContent =
      $('field10').value +
      ' · ' +
      Math.max(0, ...frame.rows.map((r) => frame.signalField[r[5]])).toFixed(3)
    return
  }
  const j = mode === 'cx' ? 2 : 1
  $('max8').textContent =
    mode === 'flow' || mode === 'cx'
      ? Math.max(0.001, ...frame.rows.map((q) => frame.fields[j][q[5]])).toFixed(2) +
        (j === 1 ? ' µm/s' : ' relative')
      : mode === 'stress'
        ? '0.17 relative'
        : '1.00'
}
for (const b of $$('[data-paint]'))
  b.onclick = () => {
    for (const q of $$('[data-paint]')) q.classList.toggle('sel', q === b)
    scene.mode = b.dataset.paint
    scale()
    scene.paint()
  }
$('home8').onclick = () => scene.reset()
$('magnify8').onclick = () => scene.zoomBy(1.25)
$('shrink8').onclick = () => scene.zoomBy(0.8)
$('wide8').onclick = () => $('organ').classList.toggle('wide8')
$('signals8').innerHTML = signals
  .map(
    (name, j) =>
      '<div class="spark8"><span>' +
      name +
      '</span><canvas width="200" height="46" id="spark8' +
      j +
      '"></canvas><output id="sig8' +
      j +
      '"></output></div>',
  )
  .join('')
function graph(el, data, ink) {
  const c = el.getContext('2d'),
    w = el.width,
    h = el.height
  c.clearRect(0, 0, w, h)
  const cap = Math.max(0.12, ...data) * 1.12
  c.beginPath()
  for (let i = 0; i < data.length; i++)
    c.lineTo((i * w) / (data.length - 1 || 1), h * (1 - data[i] / cap))
  c.lineTo(w, h * (1 - data.at(-1) / cap))
  c.lineWidth = h * 0.055
  c.strokeStyle = ink
  c.stroke()
  c.lineTo(w, h)
  c.lineTo(0, h)
  c.fillStyle = ink + '12'
  c.fill()
}
function portrait(t) {
  const c = $('profile8').getContext('2d'),
    ink = colors8[t]
  c.clearRect(0, 0, 104, 104)
  const bg = c.createRadialGradient(40, 36, 3, 52, 52, 47)
  bg.addColorStop(0, ink + '44')
  bg.addColorStop(0.69, ink + '22')
  bg.addColorStop(1, ink + '66')
  c.beginPath()
  c.arc(52, 52, 45, 0, Math.PI * 2)
  c.fillStyle = bg
  c.fill()
  for (let i = 0; i < 650; i++) {
    const a = i * 2.4,
      r = 45 * Math.sin(Math.acos(1 - (2 * i) / 650))
    c.globalAlpha = 0.25 + 0.68 * (0.5 + 0.5 * Math.sin(48 * i))
    c.fillStyle = i % 9 ? ink : '#ffffff'
    c.fillRect(52 + Math.cos(a) * r, 52 + Math.sin(a) * r, 2 + (i % 3), 2 + (i % 2))
  }
  c.globalAlpha = 1
}
function pick(id) {
  bank = []
  scene.focus = id
  scene.trail = []
  scene.paint()
  detail(true)
  dashboard?.inspect()
}
function detail(fresh = false) {
  const a = (chosen = frame.rows.find((x) => x[0] === scene.focus))
  if (!a) return
  const t = a[1],
    i = a[5],
    field = frame.fields
  if (fresh) portrait(t)
  $('title8').textContent =
    t === 4
      ? a[21] > 0.5
        ? 'FDC-like'
        : a[22] > 0.4
          ? 'MRC-like'
          : 'FRC'
      : frame.packet === 1
        ? titles[t]
        : kinds[t] + ' Aggregate particle'
  $('title8').style.color = colors8[t]
  $('id8').textContent = 'ID　' + kinds[t] + '-' + String(a[0]).padStart(4, '0')
  const rows = [
    [
      'Location',
      ['Parenchyma', 'Subcapsular sinus', 'Medullary sinus', 'Near HEV'][g.region[i]] +
        ' · ' +
        a[28],
    ],
    [
      'Position (µm)',
      a
        .slice(2, 5)
        .map((x) => x.toFixed(1))
        .join(', '),
    ],
    ['Speed', a[7].toFixed(2) + ' µm/min'],
    ['Local flow', field[1][i].toFixed(3) + ' µm/s'],
    ['Neighbors', a[19] + ''],
  ]
  if (t === 4) rows.push(['FDC score', a[21].toFixed(3)])
  fill('detail8', rows)
  fill(
    'concs8',
    ['CXCL13', 'CCL19', 'CCL21', 'IL-7', 'Bound CCL21'].map((v, j) => [
      v,
      field[j + 2][i].toFixed(4),
    ]),
  )
  if (frame.time !== last || fresh) bank.push(a.slice(8, 12))
  if (bank.length > 96) bank.shift()
  signals.forEach((_, j) => {
    graph(
      $('spark8' + j),
      bank.map((v) => v[j]),
      inks[j],
    )
    $('sig8' + j).textContent = a[j + 8].toFixed(3)
  })
}
function next(dir) {
  if (!frame) return
  const q = frame.rows
  pick(q[(q.indexOf(chosen) + dir + q.length) % q.length][0])
}
$('next8').onclick = () => next(1)
$('prev8').onclick = () => next(-1)
function show(f, play) {
  $('archive8').disabled = false
  frame = f
  const { stat: s, time, initial: init, cfg } = frame
  const fresh = !frame.rows.some((a) => a[0] === scene.focus)
  if (fresh) {
    bank = []
    scene.trail = []
    scene.focus = (f.rows.find((q) => q[1] === 0 && q[4] > 0 && q[2] < 0) || f.rows[0])[0]
  }
  dashboard?.show(f)
  scene.update(f)
  detail(fresh)
  scale()
  $('mass8').textContent =
    (f.packet > 1
      ? 'Approx.  ' + format(f.packet ** 3) + ' cells per particle'
      : 'Single cells · scaled') + (recipe && !recorded ? '  · integrated' : '  · reference')
  $('size8').textContent = cfg.trial
    ? '252 µm · ' +
      (cfg.bankF ? 'Crossed' : 'Original') +
      ' · F ' +
      (cfg.bankF ?? cfg.seed) +
      ' / P ' +
      (cfg.bankP ?? cfg.seed) +
      ' / M ' +
      cfg.motionSeed
    : cfg.length + ' µm · ' + aliases[cfg.init] + ' · ' + cfg.seed
  $('clock8').textContent = clock(time)
  $('tot8').textContent = format(s.N) + (f.packet > 1 ? ' particles' : '')
  for (let j = 0; j < 5; j++) $('n8' + j).textContent = format(s[kinds[j]])
  fill('flows8', [
    ['Afferent lymphatic', format(s.inflow)],
    ['Efferent lymphatic', format(s.outflow)],
    ['Blood uptake', format(s.absorption)],
    ['Relative flux error', s.fluxError.toExponential(1)],
  ])
  $('net8').textContent = init.edgeCount + ' links'
  fill('mech8', [
    ['Relative volume', pct(s.volume)],
    ['Mean FRC shift', s.displacement_um.toFixed(2) + ' µm'],
    ['Entry / exit', s.entered + ' / ' + s.exited],
    ['Like-neighbor excess', f.packet === 1 ? format(s.within20_pp) + ' %p' : 'Aggregate model'],
  ])
  const m = f.assay?.[1]
  $('fol8').textContent = m
    ? Math.floor(time / 600) * 10 +
      ' min · B peaks  ' +
      m.count +
      ' · FDC-linked pairs  ' +
      m.minutes +
      ' min sustained'
    : 'Follicle tracking requires the 252 µm scale.'
  if (f.tissue?.[1] && m)
    $('fol8').textContent =
      Math.floor(time / 600) * 10 +
      ' min · FDC pair streak · all  ' +
      m.minutes +
      ' min · tissue  ' +
      f.tissue[1].minutes +
      ' min'
  $('avg8').textContent = s.ERK.toFixed(3)
  if (time !== last) {
    means.push(s.ERK)
    if (means.length > 140) means.shift()
  }
  graph($('eChart8'), means, '#58ecda')
  last = time
  $('busy8').hidden = true
  if (play !== playing || !time) {
    $('go8').innerHTML = play ? '❚❚' : '▶'
    $('live8').innerHTML = play ? '<i class="lamp8"></i>Running' : 'Paused'
  }
  playing = play
}
const volume = () =>
  Object.assign(adapt(frame), { recipe: recorded ? null : recipe, events: frame.events })
function lockControls(lock) {
  recorded = lock
  exportPending = false
  for (const e of $$('#controls8 input,#more8 input,#zero8,#rate8,#go8,#step8,#restart8'))
    e.disabled = lock
  if (!lock) $('archive8').value = 'live'
}
async function viewRecord(id) {
  if (!frame) return
  if (page !== 'organ') go('organ')
  if (id === 'live') {
    if (!recorded) return
    lockControls(false)
    scene.focus = chosenLive
    scene.trail = []
    means = []
    bank = []
    last = -1
    show(saved, false)
    $('live8').textContent = 'Paused'
    portrait(chosen[1])
    for (const k in controls) {
      const e = $('set8' + k)
      e.value = saved.cfg[k]
      e.oninput()
    }
    return
  }
  if (!recorded) {
    saved = frame
    chosenLive = scene.focus
    send('pause')
  }
  lockControls(true)
  $('archive8').value = id
  if (!records) {
    const bytes = Uint8Array.from(atob($('record8').textContent), (v) => v.charCodeAt(0))
    records = await new Response(
      new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip')),
    ).json()
  }
  if (!recorded) return
  const f = records[+$('archive8').value]
  if (!f) {
    toast('No recording', true)
    return viewRecord('live')
  }
  scene.focus = 0
  scene.trail = []
  bank = []
  last = -1
  means = f.history.slice(-139).map((r) => r.ERK)
  for (const k in controls) (($('set8' + k).value = f.cfg[k]), $('set8' + k).oninput())
  show(f, false)
  $('live8').textContent = 'Replay'
}
$('archive8').onchange = () => viewRecord($('archive8').value)
function run(use = false, restart = false, trial = null) {
  const data = use ? sources8() : null
  if (use && !data) return toast('Loading references.', true)
  if (!trial && (!$('seed8').reportValidity() || !$('seed8').value)) return
  const cfg =
    restart && frame
      ? { ...frame.cfg, ...config }
      : { ...config, length: +$('length8').value, seed: +$('seed8').value, init: $('init8').value }
  if (recorded) {
    for (const k in controls) cfg[k] = saved.cfg[k]
    lockControls(false)
    for (const k in controls) {
      const e = $('set8' + k)
      e.value = cfg[k]
      e.oninput()
    }
  }
  if (trial) {
    Object.assign(cfg, trial)
    $('length8').value = cfg.length
    $('init8').value = cfg.init
    $('seed8').value = cfg.seed
    for (const k in controls) {
      const e = $('set8' + k)
      e.value = cfg[k]
      e.oninput()
    }
  }
  const extra = dashboard?.configure(cfg, restart)
  if (dashboard && !extra) return
  if ($('factors')) cfg.assayBoth = true
  if (!restart) {
    recipe = data?.recipe || null
    extRef = dashboard
      ? { ...data?.ref, ...extra.ref }
      : Object.fromEntries(
          Object.entries(data?.ref || {}).map(([r, values]) => [
            r,
            Object.fromEntries(
              Object.entries(values).filter(([gene]) =>
                ['MAPK1', 'AKT1', 'SYK', 'LCK'].includes(gene),
              ),
            ),
          ]),
        )
  }
  if (page !== 'organ') go('organ')
  exportPending = false
  worker?.terminate()
  const url = URL.createObjectURL(new Blob([$('work8').textContent], { type: 'text/javascript' }))
  worker = new Worker(url)
  URL.revokeObjectURL(url)
  const fail = (e) => {
    playing = false
    $('busy8').hidden = false
    $('busy8').textContent = 'Computation stopped ·  ' + e.message
    $('live8').textContent = 'Stopped'
  }
  worker.onerror = fail
  worker.onmessage = ({ data: d }) => {
    if (d.trace) return dashboard?.renderTrace(d.trace)
    if (d.error) return fail(d)
    if (d.history) {
      const rows = d.history
      save('organ-history.csv', csv([Object.keys(rows[0]), ...rows.map(Object.values)]))
      return
    }
    if (recorded) {
      saved = d.frame
      return
    }
    show(d.frame, d.playing)
    if (page === 'slice' && !playing) offerVolume(volume(), true)
    if (page === 'molecular' && !playing) mol(true)
    if (exportPending && !playing) {
      exportPending = false
      openExport()
    }
  }
  $('archive8').disabled = true
  last = -1
  means = []
  scene.focus = 0
  scene.trail = []
  bank = []
  frame = null
  $('busy8').hidden = false
  $('busy8').textContent = 'Computing tissue and flow'
  send('new', {
    ...extra,
    cfg,
    parameters: recipe?.parameters,
    ref: extRef,
    rate: +$('rate8').value,
  })
  send('play')
}
$('new8').onclick = () => run()
$('restart8').onclick = () => run(false, true)
$('apply8').onclick = () => run(true)
$('go8').onclick = () => send(playing ? 'pause' : 'play')
$('rate8').onchange = () => send('speed', { rate: +$('rate8').value })
$('step8').onclick = () => send('step', { n: 1 })
$('slice8').onclick = () => go('slice')
$('sliceBack8').onclick = () => go('organ')
$('openMol8').onclick = () => go('molecular')
$('audit8').onclick = () => go('evidence8')
for (const b of $$('[data-tab]'))
  b.addEventListener('click', () => {
    const prev = page
    page = b.dataset.tab
    if (prev === 'organ' && page !== 'organ') {
      send('pause')
      if (frame) offerVolume(volume(), page === 'slice')
    }
    mol(page === 'molecular')
    if (page === 'organ') scene.paint()
  })
document.addEventListener('visibilitychange', () => {
  if (document.hidden && playing) send('pause')
})
$('close8').onclick = () => $('exports8').close()
$('out8').onclick = () => {
  if (!frame) return
  if (page !== 'organ') go('organ')
  if (!recorded && playing) {
    exportPending = true
    send('pause')
    return
  }
  openExport()
}
function openExport() {
  if ($('exports8').open) return
  const f = frame,
    prefix = 'Mouse-LN-' + (f.cfg.trial || f.cfg.seed) + '-' + f.time + 's-',
    file = (suffix, rows) => save(prefix + suffix + '.csv', csv(rows))
  $('which8').textContent =
    clock(f.time) +
    ' · ' +
    (f.cfg.trial || 'Seed ' + f.cfg.seed) +
    ' · ' +
    f.cfg.length +
    ' µm · ' +
    (f.packet > 1 ? 'Aggregate particle' : 'Single cells')
  const choices = [
    ...(dashboard ? [['Reaction evidence and LEC state JSON', dashboard.download]] : []),
    [
      'Cells and signals CSV',
      () =>
        file('cells', [
          [...columns, 'lineage', 'cells_per_agent'],
          ...f.rows.map((a) => [...a, kinds[a[1]], f.packet ** 3]),
        ]),
    ],
    ['Pressure, flow and fields CSV', () => file('fields', gridRows(f))],
    [
      'FRC network CSV',
      () =>
        file('FRC', [
          ['uid1', 'uid2', 'strain', 'force_relative', 'rest_um'],
          ...f.links.map(([a, b, ...v]) => [f.net[a][3], f.net[b][3], ...v]),
        ]),
    ],
    [
      'Time series CSV · 20 s',
      () =>
        f.history
          ? file('history', [Object.keys(f.history[0]), ...f.history.map(Object.values)])
          : send('history'),
    ],
    [
      'Inputs, vessels and events JSON',
      () =>
        jsonOut(prefix + 'run.json', {
          version: dashboard ? 10 : $('factors') ? 9 : 8,
          config: f.cfg,
          initial: f.initial,
          stat: f.stat,
          events: f.events,
          parameters: f.prior,
          recipe: recorded ? null : recipe,
          kinaseRef: recorded ? {} : extRef,
          assay: f.assay,
          tissueAssay: f.tissue,
          positions: 'µm',
          agentWeight: f.packet ** 3,
          tubes: g.lines.map((l) => ({
            kind: l.kind,
            r: l.r * f.scale,
            p: l.p.map((q) => q.map((x) => x * f.scale)),
          })),
        }),
    ],
    [
      '3D view PNG',
      () => {
        const el = document.createElement('canvas')
        el.width = scene.el.width
        const strip = dashboard ? Math.max(26, Math.round(el.width / 35)) : 0
        el.height = scene.el.height + strip
        const c = el.getContext('2d')
        c.fillStyle = '#081525'
        c.fillRect(0, 0, el.width, el.height)
        c.drawImage(scene.el, 0, 0)
        if (dashboard) {
          c.fillStyle = '#c3d9e6'
          c.textBaseline = 'middle'
          c.font = Math.floor(strip * 0.47) + 'px Inter, sans-serif'
          c.fillText(credit, strip / 2, scene.el.height + strip / 2, el.width - strip)
        }
        el.toBlob((b) => save(prefix + '3D.png', b, 'image/png'))
      },
    ],
  ]
  $('exportOptions8').replaceChildren(
    ...choices.map(([name, fn]) => {
      const b = document.createElement('button')
      b.textContent = name
      b.onclick = fn
      return b
    }),
  )
  $('exports8').showModal()
}
icons()
run()
if ((typeof __NETWORK_BUILD__ === 'undefined' || !__NETWORK_BUILD__) && $('factors')) {
  require('../study/pane.js').studyPane((cfg) => {
    run(false, false, cfg)
    window.scrollTo(0, 0)
  })
  go('factors')
}
