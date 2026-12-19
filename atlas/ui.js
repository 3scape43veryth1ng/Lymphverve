const legacy =
  typeof __NETWORK_BUILD__ === 'undefined' || !__NETWORK_BUILD__
    ? require('../boundary/ui.js')
    : null
import { conditions } from '../boundary/model.js'
import { roles, colors, roleNames, isSpatial, upper } from './data.js'
import { spatialView } from './integrate.js'
import { axes, compute, spotSize, bounds, slice, sectionStats } from './hex.js'
import { paint, pick, overview, svgMap, exportGrid, valueLabel, measureName } from './plot.js'
import {
  $,
  $$,
  esc,
  format,
  pct,
  unitName,
  clock,
  toast,
  options,
  title,
  go,
  save,
  jsonOut,
  icons,
  table,
} from './utils.js'
import { library } from './library.js'
const side = [0, 1]
let snap,
  ds = [],
  ref = {},
  ready = false,
  plane = 'xy',
  spatial,
  refRevision = 0,
  manager
let volume8 = null
export const sources8 = () => (manager ? { recipe: manager.recipe(), ref } : null)
export function offerVolume(volume, use = false) {
  volume8 = volume
  if (!legacy)
    snap = { data: [volume, volume], at: 0, available: 0, playing: false, running: false }
  if (!ready) return
  setChoices()
  if (use) {
    $('data70').value = 'organ'
    if (!dataset()) $('data71').value = 'visium_pbs_0'
    setPlane('xy')
    clear(1)
  }
  clear(0)
  refresh()
}
const views = [],
  selected = [],
  locks = [],
  plots = [],
  signatures = [],
  labels = []
const fresh = () => ({ x: 0, y: 0, z: 1 })
let pans = [fresh(), fresh()]
const name = (d) => d?.displayName || conditions[d?.arm]?.[0] || 'Model'
const chartHTML = (j) =>
  '<article class="mapBox"><div class="mapTop"><div><span class="tag7" id="tag7' +
  j +
  '"></span><h2 id="plotTitle' +
  j +
  '"></h2></div><select id="data7' +
  j +
  '" aria-label="' +
  (j ? 'Right' : 'Left') +
  ' Map data"></select></div><div class="mapBody"><canvas class="sPlot" id="sPlot' +
  j +
  '" tabindex="0" aria-label="Section maps ' +
  (j + 1) +
  '"></canvas><div class="zooms">' +
  ['plus', 'minus', 'fit']
    .map(
      (key, i) =>
        '<button aria-label="' +
        ['Zoom in', 'Zoom out', 'Original size'][i] +
        '" data-zoom="' +
        j +
        key +
        '"><i data-icon="' +
        key +
        '"></i></button>',
    )
    .join('') +
  '</div>' +
  (j ? '' : '<canvas id="mini" title="3D section position"></canvas>') +
  '<small class="pin" hidden id="pin' +
  j +
  '">Pin selection</small></div><div class="mapFoot" id="foot' +
  j +
  '"></div></article>'
$('pictures').innerHTML = side.map(chartHTML).join('')
$('profiles').innerHTML = side
  .map((j) => '<div class="card inspect" id="inspect' + j + '"></div>')
  .join('')
for (const k of ['B', 'T', 'DC', 'Mac', 'NK', 'LEC', 'BEC'])
  $('metric').add(new Option(roleNames[k] + ' fraction', k))
icons()
function dataset() {
  return ds.find((d) => d.key === $('data71').value)
}
function getSpatial() {
  const d = dataset()
  if (!d) return null
  if (spatial?.key !== d.key) {
    spatial = { ...spatialView(d, ref), kind: d.kind, key: d.key, d }
    spatial.extent = bounds(spatial.items)
    options(
      $('nativeLabel'),
      Object.fromEntries(
        Object.keys(d.mapping)
          .sort()
          .map((n) => [n, n]),
      ),
      $('nativeLabel').value,
    )
    const p = spotSize(spatial)
    $('targetPitch').value = p
  }
  return spatial
}
const fmtCount = (n) => format(n)
function setChoices() {
  const base = legacy
    ? { right: 'B　' + name(snap?.data[1]), left: 'A　' + name(snap?.data[0]) }
    : {}
  const common = $('data70').value
  options(
    $('data70'),
    volume8 ? { organ: 'Physical model ·  ' + volume8.seconds + ' s', ...base } : base,
    common || 'right',
  )
  const map = Object.fromEntries(ds.filter(isSpatial).map((d) => [d.key, title(d)]))
  options(
    $('data71'),
    legacy ? { ...map, left: base.left, right: base.right } : map,
    (ready && $('data71').value) || 'visium_pbs_0',
  )
}
const setSources = (sources, newRef) => {
  const old = spatial,
    pitch = $('targetPitch').value
  ds = sources
  ref = newRef
  refRevision++
  spatial = null
  setChoices()
  if (old && old.d === dataset() && pitch > 0) {
    getSpatial()
    $('targetPitch').value = pitch
  }
  const genes = new Map()
  for (const d of ds)
    for (const g of d.genes)
      if (isSpatial(d) || Object.values(ref).some((v) => v[upper(g)] !== undefined))
        genes.set(upper(g), g)
  const gene = $('feature').value || 'CD79A'
  options($('feature'), Object.fromEntries([...genes].sort()), gene)
  if (ready) refresh()
}
function clear(j) {
  selected[j] = locks[j] = null
  pans[j] = fresh()
  signatures[j] = null
}
function selectSpatial(key) {
  $('data71').value = key
  spatial = null
  clear(1)
  refresh()
}
function getState() {
  return {
    nativeLabel: $('nativeLabel').value,
    plane,
    depth: +$('sDepth').value,
    thick: +$('sThick').value,
    pitch: +$('sPitch').value,
    metric: $('metric').value,
    gene: $('feature').value,
    left: $('data70').value,
    right: $('data71').value,
    rightPitch: +$('targetPitch').value,
  }
}
function restoreView(v) {
  if (!v || !Object.hasOwn(axes, v.plane)) return
  setPlane(v.plane)
  for (const [id, value] of Object.entries({
    metric: v.metric,
    feature: v.gene,
    data70: v.left,
    data71: v.right,
  }))
    if (Array.from($(id).options).some((o) => o.value === value)) $(id).value = value
  for (const [id, value] of Object.entries({ sDepth: v.depth, sThick: v.thick, sPitch: v.pitch }))
    if (Number.isFinite(value) && value >= +$(id).min && value <= +$(id).max) $(id).value = value
  spatial = null
  getSpatial()
  if (dataset() && Object.hasOwn(dataset().mapping, v.nativeLabel))
    $('nativeLabel').value = v.nativeLabel
  if (v.rightPitch >= 1e-6 && v.rightPitch < 1e9 && Number.isFinite(v.rightPitch))
    $('targetPitch').value = v.rightPitch
  clear(0)
  clear(1)
  refresh()
}
function onComparison() {
  $('data70').value = 'left'
  $('data71').value = 'right'
  clear(0)
  clear(1)
}
function brush(j) {
  const p = plots[j]
  if (!p) return
  if (p.view.segments && $('geometry8')) {
    p.drawLines = p.view.segments.filter(
      (q) =>
        $(
          q.kind === 'frc'
            ? 'network8'
            : ['capsule', 'scs'].includes(q.kind)
              ? 'capsule8'
              : 'vessels8',
        ).checked,
    )
  }
  paint($('sPlot' + j), p, pans[j], selected[j])
  $('pin' + j).hidden = !locks[j]
  if (j === 0) overview($('mini'), views[0].sim, p)
}
const roleLabel = (k) => roleNames[k] || 'Tie'
const optColor = (k) => colors[k] || colors.Unk
function inspect(j) {
  const p = plots[j],
    v = p.view,
    b = p.bins.get(selected[j])
  if (!b) {
    $('inspect' + j).innerHTML = '<p>No hexagons. Adjust position or thickness.</p>'
    return
  }
  const groups = Object.entries(b.counts)
    .sort((a, b) => b[1] - a[1])
    .filter((k) => k[1] > 0)
  const types = groups
    .map(
      ([k, a]) =>
        '<span><i style="background:' +
        optColor(k) +
        '"></i>' +
        roleLabel(k) +
        ' <b>' +
        (v.pred ? pct(a / b.n) : format(a)) +
        '</b></span>',
    )
    .join('')
  const bar = groups
    .map(
      ([k, a]) =>
        '<div style="background:' + optColor(k) + ';width:' + (a / b.n) * 100 + '%"></div>',
    )
    .join('')
  const note = v.organic
    ? 'Model ID'
    : v.sim
      ? 'Grid position'
      : v.kind === 'cell'
        ? 'Cell ID'
        : 'Spot ID'
  const keys = b.entries.map((r) => r.id)
  const ids =
    keys.slice(0, 3).join(', ') + (keys.length > 3 ? '  more ' + (keys.length - 3) + '' : '')
  const rawLabels =
    !v.sim && v.d.typed ? Array.from(new Set(b.entries.map((p) => p.label))).slice(0, 6) : []
  const detail = p.mode === 'gene' ? '  · expression  ' + (b.exprN || 0) + '/' + b.n + ' used' : ''
  $('inspect' + j).innerHTML =
    '<div class="caption"><h3><span class="coord">HEX　' +
    b.key +
    '</span> ' +
    esc(valueLabel(p, b)) +
    '</h3><small>' +
    format(b.x) +
    ' / ' +
    format(b.y) +
    ' ' +
    unitName(v.unit) +
    '</small></div><div class="stack7">' +
    bar +
    '</div><div class="key7">' +
    types +
    '</div><p>' +
    esc(v.metric) +
    ' · ' +
    format(b.n) +
    '' +
    (b.valid ? '  · mean residual  ' + (b.err / b.valid).toFixed(3) : '') +
    esc(detail) +
    '</p><p class="mono7">' +
    note +
    '　' +
    esc(ids) +
    '</p>' +
    (rawLabels.length ? '<p>Original　' + esc(rawLabels.join(' · ')) + '</p>' : '')
}
function keys() {
  const p = plots[0]
  if (!p || !plots[1]) return
  if (p.mode === 'type') {
    const types = new Set(plots.flatMap((p) => Array.from(p.bins.values(), (b) => b.value)))
    $('sKeys').innerHTML =
      '<div class="key7">' +
      [...roles, 'tie']
        .filter((k) => types.has(k))
        .map(
          (k) => '<span><i style="background:' + optColor(k) + '"></i>' + roleLabel(k) + '</span>',
        )
        .join('') +
      '</div><span>Click to pin · Scroll to zoom</span>'
  } else {
    const bt = p.mode === 'bt'
    $('sKeys').innerHTML =
      '<div class="gradient7"><b>' +
      (bt ? 'T dominant' : '0') +
      '</b><span class="' +
      (bt ? 'bt7' : '') +
      '"></span><b>' +
      (bt
        ? 'B dominant'
        : p.mode === 'n' || p.mode === 'gene'
          ? 'Clipped at 98th percentile'
          : '1') +
      '</b></div><span>Gray indicates missing data · Click to pin</span>'
  }
}
const controls = $('sliceTools')
const unitBox = document.createElement('label')
unitBox.id = 'grid7'
unitBox.innerHTML =
  'Measured pitch <span class="withUnit"><input id="targetPitch" type="number" min="0.000001" step="any" value="172.03"><span id="targetUnit"></span></span>'
controls.insertBefore(unitBox, $('resetSlice'))
function refresh() {
  if (!ready || !snap || (!legacy && !dataset()) || snap.available < 0 || $('slice').hidden) return
  const phys = $('data70').value === 'organ'
  const only8 = phys && dataset()
  if ($('sliceBack8')) {
    $('geometry8').hidden = !phys
    $('sliceBack8').hidden = !phys
    $('sliceBack8').textContent = phys
      ? 'Back to 3D　↗　' + volume8.seconds + ' s ·  ' + volume8.cfg.length + ' µm'
      : ''
    $('sTimeline').hidden = !legacy || !!only8
  }
  const s = getState(),
    v = getSpatial()
  s.rightPitch = +$('targetPitch').value
  const native = !!v?.d.typed
  $('metric').querySelector('[value=native]').disabled = !native
  if (!native && s.metric === 'native') s.metric = $('metric').value = 'type'
  $('nativeTool').hidden = s.metric !== 'native'
  const mode = s.metric,
    gene = $('feature').selectedOptions[0]?.text || ''
  $('geneTool').hidden = mode !== 'gene'
  $('grid7').hidden = !v
  if (v) $('targetUnit').textContent = unitName(v.unit)
  const w = axes[plane][2]
  const max = Math.ceil(
    Math.max(
      ...($('data70').value === 'organ' ? [volume8] : snap.data).map((d) =>
        d.geometry.sites.reduce((n, q) => Math.max(n, Math.abs(q[w])), 0),
      ),
    ),
  )
  $('sDepth').min = -max
  $('sDepth').max = max
  const z = +$('sDepth').value
  $('depthLabel').textContent = z + ' µm'
  $('sliceAxis').textContent = 'XYZ'[w] + ' Location'
  for (const j of side) {
    const value = $('data7' + j).value
    const d = value === 'organ' ? volume8 : snap.data[value === 'left' ? 0 : 1]
    const measured = j === 1 && v
    const pitch = measured && s.rightPitch > 0 ? s.rightPitch : measured ? v.pitch : s.pitch
    const isVol = ['cx', 'cc', 'lt'].includes(mode)
    const original = $('nativeLabel').value
    const mapped = v?.d.mapping[original]
    const layer =
      mode === 'native' && !measured
        ? mapped === 'FRC'
          ? 'frc'
          : mapped
        : measured && isVol
          ? 'gene'
          : mode
    const feature =
      mode === 'native'
        ? original
        : measured && isVol
          ? { cx: 'Cxcl13', cc: 'Ccl19', lt: 'Ltb' }[mode]
          : gene
    const sig = [
      value,
      refRevision,
      mode,
      feature,
      pitch,
      ...(measured ? [] : [snap.at, s.plane, z, s.thick]),
    ].join('|')
    if (signatures[j] === sig && (measured || views[j]?.sim === d)) {
      brush(j)
      continue
    }
    signatures[j] = sig
    const section = measured || slice(d, snap.at, plane, z, s.thick)
    if (measured) {
      labels[j] = title(v.d)
      $('tag7' + j).textContent = v.d.kind === 'cell' ? 'SPATIAL CELLS' : 'SPATIAL RNA'
    } else {
      labels[j] =
        (value === 'left' ? 'A' : 'B') +
        ' · ' +
        name(d) +
        ' · ' +
        clock(snap.at * 10) +
        ' · seed ' +
        d.seed
      $('tag7' + j).textContent = 'IN SILICO　/　' + plane.toUpperCase()
    }
    $('plotTitle' + j).textContent = measured
      ? labels[j]
      : (value === 'left' ? 'A' : 'B') + ' · ' + name(d)
    if (value === 'organ') {
      labels[j] = 'Physical model ·  ' + d.seconds + ' s · seed ' + d.seed
      $('plotTitle' + j).textContent = 'Physical model ·  ' + d.seconds + ' s'
      $('tag7' + j).textContent = 'PHYSICS　/　' + plane.toUpperCase()
    }
    views[j] = { sim: measured ? null : d }
    const p = (plots[j] = compute(section, pitch, layer, ref, feature))
    p.stats = sectionStats(p.view, p.bins)
    const n = p.bins.size
    if (!p.bins.has(selected[j])) {
      const ex = section.extent,
        x = (ex.x0 + ex.x1) / 2,
        y = (ex.y0 + ex.y1) / 2
      let min = Infinity,
        hit = null
      for (const b of p.bins.values()) {
        const dist = (b.x - x) ** 2 + (b.y - y) ** 2
        if (dist < min) {
          min = dist
          hit = b.key
        }
      }
      selected[j] = hit
      locks[j] = false
    }
    const normNote = ['gene', 'n'].includes(layer) ? '  · max  ' + format(p.max) : ''
    $('foot' + j).innerHTML =
      '<span><b>' +
      fmtCount(section.items.length) +
      '</b> ' +
      (section.kind === 'spot'
        ? 'spots'
        : section.organic && d.cfg.length === 1000
          ? 'particles'
          : 'cells') +
      '　<b>' +
      fmtCount(n) +
      '</b> hexagons</span><span>' +
      esc((layer === 'type' || layer === 'bt' ? section.metric : measureName(p)) + normNote) +
      '</span>'
    brush(j)
    inspect(j)
  }
  $('dataMeta').textContent = v
    ? (v.d.tag || v.d.name) +
      (v.pred
        ? '  · references  ' + v.pred.keys.length + ' types / markers  ' + v.pred.genes.length + ''
        : '')
    : 'Both panels share the same section, neighbors and selection.'
  let msg = v
    ? v.pred
      ? 'The right panel estimates RNA mixtures by cell type. These are not cell counts.'
      : v.d.typed
        ? 'The right panel uses input annotations.'
        : 'Insufficient markers or active references. Check expression and counts.'
    : 'Synchronized sections from two model runs.'
  if (!v && snap.data[1].frames[snap.at].adjusted)
    msg +=
      ' Compare 3D runs to check whether the initial B fraction changes giant region detection.'
  if (v?.pred)
    msg +=
      ' Unclassified ' + v.items.filter((i) => i.weights.Unk).length + ' / ' + v.items.length + '.'
  if (v?.d.fixed) msg += ' Sample collected 42 days after immunization.'
  if (v) msg += ' The two maps have independent coordinates.'
  if (mode === 'native')
    msg += ' The right panel shows the original label share and the left its mapped type share.'
  if (mode === 'residual')
    msg += ' The residual is the unexplained spot signal. Lower values indicate a closer match.'
  if (mode === 'gene')
    msg +=
      ' The virtual map averages active reference expression. It does not predict individual RNA.'
  if (v && ['cx', 'cc', 'lt'].includes(mode))
    msg += ' The right panel shows RNA for a matched gene. Model indices use different units.'
  $('stats7').innerHTML = table(
    ['Map', 'Baseline', 'Overall B share', 'Bin mean', 'Valid bins', 'Neighbor pairs', 'Moran’s I'],
    plots.map((p, j) => {
      const t = p.stats
      return [
        j ? 'Right' : 'Left',
        t.basis,
        pct(t.pooledBT),
        pct(t.meanBT),
        t.eligible + ' / ' + t.bins.size,
        t.edges,
        t.moranI == null ? '—' : t.moranI.toFixed(3),
      ]
    }),
  )
  if (phys) {
    if (!v) msg = 'Only the right panel follows the v7 clock. Coordinates are independent.'
    msg =
      'Left panel at  ' +
      volume8.seconds +
      ' s of the physical model. ' +
      (volume8.cfg.length === 1000 ? 'Particles represent multiple cells at this scale. ' : '') +
      msg
  }
  $('notice7').textContent = msg
  keys()
}
let lastD
function thresholdComparison(s) {
  const j = +$('cut').value,
    f = s.data[1]?.frames?.[s.at],
    a = f?.adjusted?.[j]
  $('diag7').hidden = !a
  if (!a) return
  const base = f.stats[j]
  const part = (n, share, g) =>
    n + ' peaks · largest  ' + (n ? pct(share) : '—') + (g ? '  · giant region' : '')
  $('diag7').textContent =
    'Integrated 3D · fixed  ' +
    (65 + 5 * j) +
    '% at  ' +
    part(base.count, base.share, base.giant) +
    '　 / adjusted initial B/T odds  ' +
    pct(a.adjustedCut) +
    ' from  ' +
    part(a.adjustedCount, a.adjustedShare, a.adjustedGiant) +
    '. Adjustment applies only to this comparison.'
}
const stateChange = (s) => {
  if (s.stopped) {
    if (snap) snap.playing = false
    $('sPlay').innerHTML = s.running ? '■' : '▶'
    $('sPlay').title = s.running ? 'Stop run' : 'Play'
    return
  }
  snap = s
  thresholdComparison(s)
  const busy = s.running
  $('sPlay').innerHTML = busy ? '■' : s.playing ? 'Ⅱ' : '▶'
  $('sPlay').title = busy ? 'Stop run' : s.playing ? 'Pause' : 'Play'
  $('run7').disabled = busy || $('run7').dataset.changed !== 'yes'
  $('hexOut').disabled = busy || s.available < 0
  $('sTimeSlider').max = Math.max(0, s.available)
  $('sTimeSlider').value = s.at
  $('sTime').textContent = clock(s.at * 10)
  $('sEnd').textContent = clock(Math.max(0, s.available) * 10)
  if (s.available < 0) {
    $('stats7').textContent = 'Preparing'
    $('simMeta').textContent = 'Computing two conditions with shared seeds.'
    for (const j of side) {
      const el = $('sPlot' + j)
      el.width = el.width
      plots[j] = null
      clear(j)
      $('inspect' + j).textContent = 'Preparing'
    }
    return
  }
  if (lastD !== s.data) {
    setChoices()
    lastD = s.data
    clear(0)
    clear(1)
  }
  $('simMeta').textContent =
    'Seed ' +
    s.data[0].seed +
    ' · ' +
    (s.running ? 'Running · ■ Stop' : s.data[1].recipe ? 'Integrated run' : 'Simulation history') +
    '  · 10 min intervals'
  refresh()
}
const isBusy = () => !!snap?.running
const pause = () => {
  if (snap?.playing) $('play').click()
}
function setPlane(key) {
  plane = key
  for (const b of $$('[data-plane]')) b.classList.toggle('on', key === b.dataset.plane)
  if (snap?.available >= 0) {
    const w = axes[plane][2]
    const max = Math.ceil(
      Math.max(
        ...($('data70').value === 'organ' ? [volume8] : snap.data).map((d) =>
          d.geometry.sites.reduce((n, q) => Math.max(n, Math.abs(q[w])), 0),
        ),
      ),
    )
    $('sDepth').min = -max
    $('sDepth').max = max
  }
  $('sDepth').value = 0
  clear(0)
  if (!dataset()) clear(1)
}
for (const b of $$('[data-plane]'))
  b.onclick = () => {
    setPlane(b.dataset.plane)
    refresh()
  }
$('sDepth').oninput = refresh
for (const id of ['sPitch', 'sThick', 'targetPitch'])
  $(id).onchange = () => {
    const el = $(id)
    if (!el.value || !el.checkValidity() || el.valueAsNumber > 1e9)
      el.value = id === 'sPitch' ? 12 : id === 'sThick' ? 24 : spatial?.pitch || 1
    if (id !== 'targetPitch') clear(0)
    if (id === 'targetPitch' || !dataset()) clear(1)
    refresh()
  }
$('resetSlice').onclick = () => {
  setPlane('xy')
  $('sThick').value = 24
  $('sPitch').value = 12
  if (spatial) $('targetPitch').value = spatial.pitch
  clear(1)
  refresh()
}
$('nativeLabel').onchange = $('metric').onchange = $('feature').onchange = refresh
$('sPlay').onclick = () => $(isBusy() ? 'run' : 'play').click()
$('sTimeSlider').oninput = (e) => {
  if (!isBusy()) legacy?.navigate(+e.target.value)
}
$('sNext').onclick = () => $('next').click()
$('sPrev').onclick = () => $('prev').click()
$('s3d').onclick = () => go('lab')
for (const j of side) {
  $('data7' + j).onchange = () => {
    clear(j)
    refresh()
  }
  const el = $('sPlot' + j)
  let start
  el.onpointerdown = (e) => {
    el.setPointerCapture(e.pointerId)
    start = [e.clientX, e.clientY, pans[j].x, pans[j].y]
  }
  function point(e) {
    const p = plots[j]
    if (!p) return
    const hit = pick(el, p, e.offsetX, e.offsetY)
    if (hit) {
      for (const k of dataset() || $('data70').value === 'organ' ? [j] : side) {
        if (hit.key !== selected[k] && plots[k]?.bins.has(hit.key)) {
          selected[k] = hit.key
          brush(k)
          inspect(k)
        }
      }
    }
    return hit
  }
  el.onpointermove = (e) => {
    if (!plots[j]) return
    if (start) {
      pans[j].x = start[2] + e.clientX - start[0]
      pans[j].y = start[3] + e.clientY - start[1]
      brush(j)
    } else if (!locks[j]) point(e)
  }
  el.onpointerup = (e) => {
    if (start && Math.hypot(e.clientX - start[0], e.clientY - start[1]) < 5) {
      const old = selected[j],
        hit = point(e)
      locks[j] = !!hit && (!locks[j] || hit.key !== old)
      brush(j)
      if (!dataset() && plots[1 - j]) {
        locks[1 - j] = locks[j] && selected[j] === selected[1 - j]
        brush(1 - j)
      }
    }
    start = null
  }
  el.onpointercancel = () => (start = null)
  function zoom(f, x = 0, y = 0) {
    const a = pans[j],
      z = Math.max(0.6, Math.min(10, a.z * f))
    a.x = x - ((x - a.x) * z) / a.z
    a.y = y - ((y - a.y) * z) / a.z
    a.z = z
    brush(j)
  }
  el.onwheel = (e) => {
    e.preventDefault()
    zoom(
      Math.exp(-0.001 * e.deltaY),
      e.offsetX - el.clientWidth / 2,
      e.offsetY - el.clientHeight / 2,
    )
  }
  for (const b of $$('[data-zoom^="' + j + '"]'))
    b.onclick = () => {
      if (b.dataset.zoom.endsWith('fit')) {
        pans[j] = fresh()
        brush(j)
      } else zoom(b.dataset.zoom.endsWith('plus') ? 1.35 : 1 / 1.35)
    }
}
const snapshot = () => ({
  settings: getState(),
  time: $('data70').value === 'organ' ? volume8.seconds / 60 : 10 * snap.at,
  physicalRun:
    $('data70').value === 'organ'
      ? {
          seconds: volume8.seconds,
          config: volume8.cfg,
          parameters: volume8.parameters,
          metrics: volume8.stat,
          events: volume8.events,
          atlas: volume8.recipe,
        }
      : undefined,
  v7Minute: 10 * snap.at,
  record: snap.data.map((d) => ({ seed: d.seed, arm: d.arm, parameters: d.parameters })),
  run: snap.data[1].recipe || null,
  currentSources: manager.recipe(),
  sections: plots.map((p) => p.stats),
  adjusted3D: snap.data[1].frames[snap.at].adjusted,
  cuts: [0.65, 0.7, 0.75],
  labels,
})
$('hexOut').onclick = () => {
  if (!plots[0] || !manager) return
  if (isBusy()) return toast('Finish or stop the run before exporting.')
  pause()
  $('outOptions').replaceChildren()
  for (const j of side) {
    const p = plots[j],
      label = labels[j],
      f =
        'LV-' +
        (j + 1) +
        '-' +
        (p.view.organic
          ? 'phys-' + volume8.seed + '-' + volume8.seconds + 's-' + plane
          : p.view.sim
            ? 'seed' + snap.data[0].seed + '-min' + 10 * snap.at + '-' + plane
            : 'spatial')
    const t = document.createElement('h3')
    t.textContent = label
    $('outOptions').append(t)
    for (const [type, fn] of [
      ['Hexagons CSV', () => save(f + '-hex.csv', exportGrid(p, label))],
      ['Cells / spots CSV', () => save(f + '-rows.csv', exportGrid(p, label, true))],
      ['Vector SVG', () => save(f + '.svg', svgMap(p, label), 'image/svg+xml')],
    ]) {
      const b = document.createElement('button')
      b.textContent = type
      b.onclick = fn
      $('outOptions').append(b)
    }
  }
  const b = document.createElement('button')
  b.textContent = 'Run and slice settings JSON'
  b.onclick = () => jsonOut('Lymphverve-view.json', snapshot())
  $('outOptions').append(document.createElement('hr'), b)
  $('export7').showModal()
}
$('closeOut').onclick = () => $('export7').close()
window.addEventListener('resize', () => {
  if (ready && !$('slice').hidden) {
    brush(0)
    brush(1)
  }
})
async function boot() {
  legacy?.subscribe(stateChange)
  manager = await library({
    setSources,
    selectSpatial,
    isBusy,
    onComparison,
    viewSettings: getState,
    restoreView,
  })
  ready = true
  if (volume8) setChoices()
  if (!legacy && volume8) $('data70').value = 'organ'
  refresh()
}
boot().catch((e) => {
  console.error(e)
  toast('Initialization error ·  ' + e.message, true)
})

for (const a of $$('#geometry8 input')) a.onchange = () => brush(0)
