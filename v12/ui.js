import { trajectory, findExample } from '../v13/path-ui.js'
import { profiles } from '../v13/biology.js'
import { hexes } from '../v10/pair.js'
import { $, save, jsonOut, table } from '../atlas/utils.js'
import { credit } from '../v10/credit.js'
import { csv } from '../atlas/data.js'
import { Scene } from '../organ/scene.js'
import { grid8 as g } from '../organ/anatomy.js'
import { diameter } from '../organ/seed.js'
import {
  study13,
  metrics13,
  cell13,
  setup13,
  load13,
  input13,
  reset13,
  resetLibrary,
  setColors,
  paint13,
  legend13,
} from '../v13/ui.js'
import { screen } from './analysis.js'

const num = (v) => v.toLocaleString('en-US', { maximumFractionDigits: 1 })
const pct = (v) => (v * 100).toFixed(1) + '%'
const pass = (v) => (v === 1 ? 'Pass' : v === 0 ? 'Miss' : '—')
const green = '#50dfd1',
  purple = '#bb9aff',
  amber = '#faba69'
function chart(title, data, cursor, lines, unit, dose) {
  const n = data.at(-1).minute || 60
  const x = (t) => 42 + (319 * t) / n
  const values = lines.map(([, fn]) => data.map(fn))
  let lo = Math.min(0, ...values.flat()),
    hi = Math.max(1, ...values.flat())
  const y = (v) => 12 + (107 * (hi - v)) / (hi - lo)
  const txt = (x, y, t, anchor = 'end') =>
    '<text fill="#a4b5c9" font-size="10" text-anchor="' +
    anchor +
    '" x="' +
    x +
    '" y="' +
    y +
    '">' +
    t +
    '</text>'
  let out =
    '<div><h3>' +
    title +
    '</h3><small>' +
    lines
      .map(
        ([name, , color], i) =>
          '<span style="color:' +
          color +
          '">' +
          name +
          ' ' +
          num(values[i][cursor]) +
          unit +
          '</span>',
      )
      .join('　') +
    '</small><svg viewBox="0 0 376 148" role="img" aria-label="' +
    title +
    '">'
  if (dose.dose && dose.start * 60 < n)
    out +=
      '<rect x="' +
      x(dose.start * 60) +
      '" width="' +
      (319 * Math.min(n - dose.start * 60, dose.duration * 60)) / n +
      '" y="12" height="107" fill="#ffa55524"/>'
  for (const v of [lo, (hi + lo) / 2, hi])
    out += txt(37, y(v) + 3, num(v) + unit) + '<path d="M42 ' + y(v) + 'h319" stroke="#26394d"/>'
  for (const t of [0, n / 2, n]) out += txt(x(t), 139, num(t / 60) + ' h', 'middle')
  out +=
    '<path stroke="#798b9e" stroke-dasharray="3 4" d="M' + x(data[cursor].minute) + ' 12v107"/>'
  for (const [i, vals] of values.entries()) {
    out +=
      '<polyline fill="none" stroke-width="1.8" stroke="' +
      lines[i][2] +
      '" points="' +
      vals.map((v, j) => x(data[j].minute).toFixed(1) + ',' + y(v).toFixed(1)).join(' ') +
      '"/>'
    out +=
      '<circle cx="' +
      x(data[cursor].minute) +
      '" cy="' +
      y(vals[cursor]) +
      '" r="3" fill="' +
      lines[i][2] +
      '"/>'
  }
  return out + '</svg></div>'
}
function section(canvas, geometry, frame) {
  const bins = new Map()
  for (const a of frame.rows) {
    const [x, y, z] = geometry.slots[a[2]]
    if (Math.abs(z) >= 12) continue
    const q = (x - y / Math.sqrt(3)) / 9,
      r = (2 * y) / (9 * Math.sqrt(3))
    const cube = [q, r, -q - r],
      point = cube.map(Math.round),
      err = cube.map((v, i) => Math.abs(point[i] - v))
    point[err.indexOf(Math.max(...err))] -= point[0] + point[1] + point[2]
    const key = point.join(',')
    if (!bins.has(key)) bins.set(key, [point[0], point[1], 0, 0])
    const v = bins.get(key)
    v[2] += a[1]
    v[3]++
  }
  hexes(canvas, bins.values())
}
function visual(result, frame, r, scene) {
  const geo = result.geometry,
    scale = frame.scale,
    factor = scale / 0.36
  const gene = +$('color12').value
  scene.mode = gene < 0 && gene >= -3 ? 'cell' : 'erk'
  scene.flags.frc = $('net12').checked
  scene.flags.labels = false
  scene.flags.blood = $('vessels12').checked
  scene.flags.sinus = scene.flags.blood
  const section = $('slice12').checked
  scene.flags.shell = !section
  const coords = (a) => a.slice(0, 3).map((x) => x * factor)
  const rows = []
  for (const [index, a] of frame.rows.entries()) {
    const detail = frame.details?.[index]
    const p = geo.slots[a[2]]
    if (section && Math.abs(p[2]) >= 12) continue
    const value =
      gene === -4
        ? detail[8]
        : gene === -5
          ? detail[6]
          : gene === -6
            ? detail[7]
            : gene === -7
              ? (detail[11] ?? 0)
              : (a[8 + gene] ?? 0)
    rows.push([a[0], paint13(detail, a[1], gene), ...coords(p), 0, diameter[a[1]] / 2, 0, value])
  }
  const net = geo.nodes.map(coords)
  if (gene === -1) {
    for (const [i, a] of geo.other.entries())
      if (!section || Math.abs(a[2]) < 12)
        rows.push([-10000 - i, a[3], ...coords(a), 0, diameter[a[3]] / 2])
    for (const [i, a] of net.entries())
      if (!section || Math.abs(geo.nodes[i][2]) < 12)
        rows.push([-i - 1, 4, ...a, 0, frame.fdc[i] >= 0.5 ? 5.8 : 3.5])
  }
  const links = geo.edges.map(([i, j]) => [i, j, 0, r.tension])
  scene.update({
    rows,
    net,
    links,
    scale,
    cfg: { length: 252 },
    sprouts: frame.sprouts,
    diameters: g.lines.map((l) => (l.kind === 'sinus' ? r.lymph : 1)),
  })
  $('legend12').innerHTML =
    (legend13[gene] ??
      (gene < 0
        ? '<span class="t12">● T cells</span>　<span class="b12">● B cells</span>　Larger green dots · FDC-like'
        : result.markers[gene] + ' · relative signal, lymphocytes only')) +
    (section ? '　24 µm cell slab · full vessel overlay' : '') +
    '　Drag to rotate · scroll to zoom · click to inspect'
}
const controls = [
  ['thymus', 'Thymus / h', 3.25, 10],
  ['marrow', 'Marrow / h', 8, 30],
  ['selection', 'B maturation', 0.4, 1],
  ['recirculate', 'Return fraction', 1, 1],
  ['entry', 'HEV supply', 1, 2],
  ['pnad', 'PNAd', 1, 1],
  ['exit', 'Sinus exit', 1, 2],
  ['taxis', 'Chemotaxis', 1, 2],
  ['il7', 'IL-7', 1, 2],
  ['baff', 'BAFF', 1, 2],
  ['vegf', 'VEGF', 1, 2],
  ['ifng', 'IFN-γ', 1, 2],
  ['th2', 'IL-4 / IL-13', 0, 1],
  ['th17', 'IL-17A', 0, 1],
  ['proliferation', 'Division', 1, 2],
  ['dp', 'Pressure (mPa)', 15, 40],
]
export function circulationUI() {
  setup13()
  const archive = JSON.parse($('study12').textContent)
  const hybridArchive = JSON.parse($('study13').textContent)
  study13(hybridArchive)
  const recordings = { ...hybridArchive?.archive, ...archive?.archive }
  let current,
    worker,
    interval,
    epoch = 0
  const scene = new Scene($('view12'), (id) => {
    scene.focus = id
    render()
  })
  new ResizeObserver(() => scene.paint()).observe(scene.el)
  const status = (t) => ($('status12').textContent = t)
  const idx = () => +$('time12').value
  const pause = () => {
    clearInterval(interval)
    interval = null
    $('play12').textContent = 'Play'
  }
  const stop = () => {
    epoch++
    if (worker) {
      worker.terminate()
      worker = null
    }
    $('run12').disabled = false
    $('cancel12').hidden = true
    pause()
  }
  function inspect(f) {
    const id = scene.focus
    const a = f.rows.find((x) => x[0] === id)
    const info = cell13(current, f, f.rows.indexOf(a))
    $('genes12').replaceChildren()
    $('cell12').textContent = 'Cell inspection'
    if (!a) {
      if (id < 0 && id > -10000) {
        $('cell12').textContent = 'Stromal node ' + -id
        $('identity12').textContent = 'FDC-like score ' + f.fdc[-id - 1].toFixed(2)
      } else if (id <= -10000 && current.geometry.staticProfiles) {
        const profile = (current.referenceData || profiles).profiles[
          current.geometry.staticProfiles[-10000 - id]
        ]
        $('cell12').textContent = profile[1] + ' · resident'
        $('identity12').textContent = 'Atlas barcode ' + profile[0] + ' · fixed scaffold cell'
      } else
        $('identity12').textContent =
          id > 0
            ? 'Cell ' + id + ' is absent from this tissue frame.'
            : 'Select a T cell, B cell or stromal node.'
      return
    }
    $('cell12').textContent = (a[1] ? 'B' : 'T') + ' cell ' + a[0] + ' · clone ' + a[3]
    const p = current.geometry.slots[a[2]].slice(0, 3).map((x) => num((x * f.scale) / 0.36))
    $('identity12').textContent =
      info +
      a[6] +
      ' · generation ' +
      a[4] +
      ' · visits ' +
      a[5] +
      ' · ' +
      num(a[7]) +
      ' hops · (' +
      p.join(', ') +
      ') µm'
    $('genes12').innerHTML = current.markers
      .map(
        (k, i) =>
          '<div class="gene12"><span>' +
          k +
          '</span><i><em style="width:' +
          pct(a[i + 8]) +
          '"></em></i><b>' +
          a[i + 8].toFixed(2) +
          '</b></div>',
      )
      .join('')
  }
  function render() {
    if (!current) return
    const { rows, snapshots, cfg } = current
    const frame = snapshots[idx()],
      cursor = frame.minute / 10,
      r = rows[cursor],
      first = rows[0]
    $('hour12').textContent = num(r.minute / 60) + ' h'
    $('title12').textContent =
      (current.version === 13 ? 'v13 · ' : 'v12 · ') +
      'FRC ' +
      cfg.F +
      ' · ' +
      cfg.pattern +
      (cfg.dose ? ' · pulse' : ' · resting')
    $('empty12').hidden = true
    $('live12').innerHTML = [
      ['T cells', num(r.T)],
      ['B cells', num(r.B)],
      ['Tissue cells', num(r.N)],
      ['Relative volume', pct(r.volume)],
      ['Lymphatic surface', pct(r.lymph)],
      ['FDC-like nodes', r.fdc],
      ['B-rich candidates', r.tissue70_candidates],
      ['Pair duration', num(r.tissue70_minutes / 60) + ' h'],
      ['Active T / B', r.activeT + ' / ' + r.activeB],
    ]
      .map(([k, v]) => '<div><span>' + k + '</span><b>' + v + '</b></div>')
      .join('')
    setColors(current)
    metrics13(current, r)
    visual(current, frame, r, scene)
    if (!scene.focus) scene.focus = (frame.rows.find((a) => a[9] > 0.2) || frame.rows[0])?.[0] ?? 0
    inspect(frame)
    trajectory(current, frame, scene.focus)
    $('sections12').hidden = false
    section($('sectionStart12'), current.geometry, snapshots[0])
    section($('sectionNow12'), current.geometry, frame)
    $('sectionHour12').textContent = num(frame.minute / 60) + ' h'
    $('sectionNote12').innerHTML =
      '<span class="t12">T-rich</span> to <span class="b12">B-rich</span> · opacity reflects local count. In the full 3D node the B fraction in the inner / outer radial thirds is ' +
      pct(r.innerB) +
      ' / ' +
      pct(r.outerB) +
      '. The three-dimensional assay uses all cells.'
    const summary = screen(rows)
    $('criterion12').textContent = summary
      ? 'Through ' +
        num(rows.at(-1).minute / 60) +
        ' h · balance ' +
        pass(summary.stable) +
        ' · terminal pair ' +
        pass(summary.persistent)
      : 'At least 48 h required for balance screening'
    const relative = (k) => (x) => 100 * (x[k] / first[k] - 1)
    const draw = (t, l, u = '%') => chart(t, rows, cursor, l, u, cfg)
    $('charts12').innerHTML =
      draw('Change from initial count', [
        ['T', relative('T'), green],
        ['B', relative('B'), purple],
      ]) +
      draw('Structural change', [
        ['Volume', relative('volume'), green],
        ['Lymphatic surface', relative('lymph'), amber],
      ]) +
      draw(
        'Activation and cycling',
        [
          ['Active', (x) => x.activeT + x.activeB, amber],
          ['Divisions', (x) => x.divisionsT + x.divisionsB, purple],
        ],
        '',
      )
    $('ledger12').innerHTML = table(
      [
        'Lineage',
        'Blood',
        'Lymph',
        'Maturing',
        'HEV entries',
        'Re-entries',
        'New source entries',
        'Exits',
        'Deaths',
        'Divisions',
        'Net',
        'Sinus exposure',
      ],
      ['T', 'B'].map((t) => [
        t,
        ...[
          'blood',
          'out',
          'maturing',
          'admit',
          'returned',
          'newAdmit',
          'exits',
          'deaths',
          'divisions',
        ].map((k) => num(r[k + t])),
        num(r[t] - first[t]),
        r['cellMin' + t] ? pct(r['sinusMin' + t] / r['cellMin' + t]) : '—',
      ]),
    )
    $('note12').textContent =
      'Flow counts accumulate through the displayed frame. Re-entries and first admissions of new emigrants are subsets of HEV entries. ' +
      (cfg.dose ? 'Shading marks the soluble pulse. ' : '') +
      'The vertical line marks the frame. Full time series are sampled every ten minutes.'
    $('curves12').hidden = false
    $('json12').disabled = $('export12').disabled = false
  }
  function show(r, index) {
    current = r
    const last = r.snapshots.length - 1
    $('time12').max = last
    $('time12').value = index ?? last
    $('time12').disabled = $('play12').disabled = !last
    render()
  }
  function cohort() {
    const arm = $('arm12').value
    const rows = archive.summary.filter((a) =>
      arm === 'controls' ? !['rest', 'mixed', 'pulse'].includes(a.arm) : a.arm === arm,
    )
    const count = (k) => rows.filter((a) => a[k]).length
    $('conclusion12').textContent =
      arm === 'controls'
        ? 'Single mechanistic comparisons on FRC 301. Durations vary.'
        : count('stable') +
          ' / ' +
          rows.length +
          ' met the balance criterion · ' +
          count('persistent') +
          ' / ' +
          rows.length +
          ' kept a terminal pair · ' +
          count('joint') +
          ' / ' +
          rows.length +
          ' met both.'
    $('cohortTable12').innerHTML = table(
      ['Condition', 'FRC', 'Motion', 'Hours', 'T', 'B', 'Volume', 'Pair (h)', 'Balance', 'Both'],
      rows.map((r) => [
        r.arm,
        r.F,
        r.stream ? 403 : 401,
        r.hours,
        num(r.T),
        num(r.B),
        pct(r.volume),
        num(r.tissue70_hours),
        pass(r.stable),
        pass(r.joint),
      ]),
    )
  }
  async function replay() {
    stop()
    const key = $('archiveSelect12').value
    if (!key) return
    const token = epoch
    status('Loading recording…')
    try {
      const bytes = Uint8Array.from(atob(recordings[key]), (a) => a.charCodeAt(0))
      const parsed = await new Response(
        new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip')),
      ).json()
      if (token !== epoch) return
      scene.focus = 0
      load13(parsed)
      const c = parsed.cfg
      for (const [id, k] of [
        ['pattern', 'pattern'],
        ['hours', 'hours'],
        ['motion', 'M'],
        ['traffic', 'traffic'],
        ['dose', 'dose'],
        ['f', 'F'],
        ['start', 'start'],
        ['duration', 'duration'],
        ...controls.map(([k]) => [k, k]),
      ])
        $(id + '12').value = c[k]
      $('pulse12').hidden = !c.dose
      show(
        parsed,
        parsed.snapshots.findIndex(
          (a) =>
            a.minute ===
            (c.pattern === 'experienced' ? 0 : c.dose ? (parsed.version === 13 ? 48 : 36) : 168) *
              60,
        ),
      )
      status(
        'Recorded trajectory · ' + key + '. Change settings and run to start a new experiment.',
      )
    } catch (e) {
      status(e.message)
    }
  }
  function start() {
    const value = (id) => +$(id + '12').value
    if (
      [...document.querySelectorAll('#turn12 input[type=number]')].some(
        (a) => !a.reportValidity() || a.value === '',
      )
    )
      return status('Check numerical inputs.')
    const cfg = {
      ...input13(),
      F: value('f'),
      M: value('motion'),
      traffic: value('traffic'),
      hours: value('hours'),
      pattern: $('pattern12').value,
      dose: value('dose'),
      start: value('start'),
      duration: value('duration'),
      ...Object.fromEntries(controls.map(([k]) => [k, value(k)])),
    }
    if (cfg.dose && cfg.start >= cfg.hours)
      return status('The pulse must start before the end of this run.')
    stop()
    scene.focus = 0
    $('run12').disabled = true
    $('cancel12').hidden = false
    status('Building the tissue and resolving blood flow…')
    const url = URL.createObjectURL(
      new Blob([$('worker12').textContent], { type: 'text/javascript' }),
    )
    worker = new Worker(url)
    URL.revokeObjectURL(url)
    const token = epoch
    const fail = (message) => {
      stop()
      status(message)
    }
    worker.onerror = (e) => fail(e.message)
    worker.onmessage = ({ data: d }) => {
      if (token !== epoch) return
      if (d.type === 'error') return fail(d.message)
      if (d.type === 'progress') return status('Simulating ' + d.hour + ' / ' + cfg.hours + ' h')
      if (d.type === 'frame') {
        if (d.geometry) {
          current = {
            cfg: d.cfg,
            version: cfg.hybrid ? 13 : 12,
            referenceData: cfg.reference,
            markers: d.markers,
            geometry: d.geometry,
            rows: [],
            snapshots: [],
            credit,
          }
          $('archiveSelect12').value = ''
        }
        current.rows.push(...d.rows)
        current.snapshots.push(d.frame)
        show(current)
        status('Simulating ' + d.frame.minute / 60 + ' / ' + cfg.hours + ' h')
      }
      if (d.type === 'done') {
        current.rows = d.rows
        if (d.tracking) current.tracking = d.tracking
        stop()
        show(current)
        status('Completed ' + cfg.hours + ' h · tissue and systemic budgets verified.')
      }
    }
    worker.postMessage(cfg)
  }
  $('inputs12').innerHTML = controls
    .map(
      ([k, title, v, max]) =>
        '<label>' +
        title +
        '<input type="number" min="0" step="any" max="' +
        max +
        '" value="' +
        v +
        '" id="' +
        k +
        '12"></label>',
    )
    .join('')

  $('dose12').onchange = () => ($('pulse12').hidden = !+$('dose12').value)
  $('reset12').onclick = () => {
    resetLibrary()
    for (const input of document.querySelectorAll('.form12 input:not([type=file])'))
      input.value = input.defaultValue
    for (const input of document.querySelectorAll('.form12 select')) input.selectedIndex = 0
    reset13()
    $('hours12').value = 168
    $('pulse12').hidden = true
  }
  $('example13').onclick = () => {
    pause()
    const id = findExample(current.snapshots[idx()], $('findPath13').value)
    if (id == null) {
      $('pathMessage13').textContent = 'No such cell with a usable reference in this frame.'
      return
    }
    scene.focus = id
    render()
  }
  $('play12').onclick = () => {
    if (interval) return pause()
    if (idx() === +$('time12').max) {
      $('time12').value = 0
      render()
    }
    $('play12').textContent = 'Pause'
    interval = setInterval(() => {
      $('time12').value = idx() + 1
      render()
      if (idx() === +$('time12').max) pause()
    }, 800)
  }
  $('run12').onclick = start
  $('cancel12').onclick = () => {
    stop()
    status('Stopped. The last completed frame is available.')
  }
  $('time12').oninput = () => {
    pause()
    render()
  }
  for (const id of ['color12', 'net12', 'vessels12', 'slice12']) $(id).onchange = render
  $('center12').onclick = () => scene.reset()
  $('fine12').onclick = () => document.querySelector('[data-tab=organ]').click()
  $('json12').onclick = () => jsonOut('Lymphverve-trajectory.json', current)
  $('export12').onclick = () => {
    const keys = Object.keys(current.rows[0])
    save(
      'Lymphverve-circulation.csv',
      csv([
        ['credit', 'F', 'M', 'traffic', 'pattern', 'dose', ...keys],
        ...current.rows.map((r) => [
          credit,
          ...['F', 'M', 'traffic', 'pattern', 'dose'].map((k) => current.cfg[k]),
          ...keys.map((k) => r[k]),
        ]),
      ]),
    )
  }
  if (Object.keys(recordings).length) {
    $('archiveWrap12').hidden = false
    if (archive) {
      $('cohort12').hidden = false
      $('arm12').onchange = cohort
      cohort()
    }
    for (const key of Object.keys(recordings)) {
      if (key.startsWith('v13-')) {
        $('archiveSelect12').add(
          new Option(
            key
              .replace('v13-', 'v13 · ')
              .replace('earlyRest', 'early naive resting')
              .replace('earlyPulse', 'early naive pulse')
              .replace('-', ' · FRC '),
            key,
          ),
        )
        continue
      }
      const [arm, f] = key.split('-')
      $('archiveSelect12').add(
        new Option(
          'v12 · FRC ' +
            f +
            ' · ' +
            { pulse: 'Antigen pulse', rest: 'Anatomical start', mixed: 'Mixed start' }[arm],
          key,
        ),
      )
    }
    if (recordings['v13-earlyRest-301']) $('archiveSelect12').value = 'v13-earlyRest-301'
    $('archiveSelect12').onchange = replay
  }
  document.querySelector('[data-tab=turn12]').addEventListener('click', () => {
    if (Object.keys(recordings).length && !current && !worker) replay()
    else scene.paint()
  })
  document
    .querySelectorAll('[data-tab]:not([data-tab=turn12])')
    .forEach((b) => b.addEventListener('click', pause))
}
