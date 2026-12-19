import { $, table } from '../atlas/utils.js'
import { profiles, validateAtlas } from './biology.js'
import { transfer } from './transfer.js'
const fmt = (n) => n.toLocaleString('en-US', { maximumFractionDigits: 1 })
const rate = (n, total) => (total ? fmt((100 * n) / total) + '%' : '—')
const extra = [
  'nodes',
  'repertoire',
  'stepSeconds',
  'spleen',
  'branches',
  'mobility',
  'help',
  'advection',
  'portals',
  'early',
]
export const scheme = () => $('method13').value === 'hybrid'
let custom = null
export function reset13() {
  const hybrid = scheme()
  $('inputs13').hidden = !hybrid
  for (const key of ['section', 'experienced']) {
    const o = $('pattern12').querySelector('[value=' + key + ']')
    o.disabled = !hybrid
    if (!hybrid && o.selected) $('pattern12').value = 'anatomical'
  }
  $('hint13').textContent = hybrid
    ? 'A projected section initializes the reference option. Its placement scores are discarded before stepping. Experienced tissue adds GC B and Tfh seeds.'
    : 'The earlier solver uses a single return pool and short-range signals.'
}
export function setup13() {
  $('method13').onchange = reset13
  $('ref13').onchange = async (e) => {
    custom = null
    const f = e.target.files[0]
    if (!f) return
    try {
      if (f.size > 40e6) throw Error('Choose a JSON reference below 40 MB.')
      custom = validateAtlas(JSON.parse(await f.text()))
      $('refInfo13').textContent =
        custom.profiles.length + ' local profiles · applies to next experiment'
    } catch (err) {
      $('ref13').value = ''
      $('refInfo13').textContent = err.message + ' · bundled reference retained'
    }
  }
  reset13()
}
export function resetLibrary() {
  custom = null
  $('ref13').value = ''
  $('refInfo13').textContent = 'Bundled GSE173778 · batch 2'
}
export const input13 = () =>
  scheme()
    ? {
        hybrid: true,
        reference: custom,
        params: Object.fromEntries(extra.map((k) => [k, +$(k + '13').value])),
      }
    : {}
export function load13(current) {
  $('method13').value = current.version === 13 ? 'hybrid' : 'legacy'
  if (current.version === 13) for (const k of extra) $(k + '13').value = current.cfg[k] ?? 0
  reset13()
}
export function setColors(current) {
  const hybrid = current.version === 13
  const select = $('color12')
  const tag = current.cfg.early ? 'early' : hybrid ? '13' : '12'
  if (tag === select.dataset.engine) return
  select.dataset.engine = tag
  select.replaceChildren(new Option('Cell type', -1))
  if (hybrid) {
    for (const [name, i] of [
      ['Microdomains', -2],
      ['Cell fate', -3],
      ['Local antigen', -4],
      ['CXCR5 cue', -5],
      ['CCR7 cue', -6],
    ])
      select.add(new Option(name, i))
  }
  if (current.cfg.early) select.add(new Option('Pseudotime', -7))
  current.markers.forEach((k, i) => select.add(new Option(k, i)))
}
export const zoneColors = { 'T-rich': 0, 'B-rich': 1, IFZ: 2, 'T–B interface': 3, Mixed: 4 }
export const fateColors = { Tfh: 2, 'GC B': 3, Plasma: 4 }
export function paint13(details, kind, gene) {
  if (gene === -2) return zoneColors[details[2]]
  if (gene === -3) return fateColors[details[1]] ?? kind
  return kind
}
export function cell13(run, frame, index) {
  $('reference13').hidden = true
  if (!frame.details || index < 0) return ''
  const rec = frame.details[index]
  const db = run.referenceData || profiles
  const row = db.profiles[rec[0]]
  $('reference13').hidden = false
  $('barcode13').textContent =
    row[0] + ' · ' + row[1] + ' · observed reference, sampled with replacement'
  $('markers13').replaceChildren()
  for (const [i, k] of db.genes.entries()) {
    const cell = document.createElement('span')
    cell.textContent = k + ' ' + row[i + 4].toFixed(2)
    if (!row[i + 4]) cell.style.opacity = '.56'
    $('markers13').append(cell)
  }
  const expression = transfer(
    { genes: db.genes, markers: run.markers },
    frame.rows[index].slice(8),
    row,
  )
  $('estimates13').innerHTML = table(
    ['Target', 'Baseline', 'Conditional', 'Δ', 'Test RMSE', 'Beats mean'],
    expression.map((e) => [
      e.gene,
      e.base.toFixed(3),
      e.value.toFixed(3),
      e.delta.toFixed(3),
      e.error.toFixed(3),
      e.improved ? 'Yes' : 'No',
    ]),
  )
  $('local13').textContent =
    'Synthetic epitope ' +
    rec[3] +
    ' · affinity ' +
    rec[4].toFixed(2) +
    ' · selections ' +
    rec[5] +
    ' · CXCR5 cue ' +
    rec[6].toFixed(2) +
    ' · CCR7 cue ' +
    rec[7].toFixed(2) +
    ' · soluble antigen ' +
    rec[8].toFixed(2) +
    ' · FDC archive ' +
    rec[9].toFixed(2)
  return row[1] + ' · ' + rec[1] + ' · ' + rec[2] + ' · '
}
export function metrics13(run, r) {
  const modern = run.version === 13
  $('stats13').hidden = !modern
  if (!modern) return
  $('site13').textContent =
    run.cfg.nodes +
    ' LN compartments · ' +
    (run.cfg.spleen ? 'with spleen' : 'no spleen') +
    ' · ' +
    run.cfg.stepSeconds +
    ' s transport'
  $('zones13').innerHTML = [
    ['Interface sites', r.border],
    ['IFZ candidates', r.ifz],
    ['Tfh-like', r.Tfh],
    ['GC B-like', r.GCB],
    ['Plasma-like', r.plasma],
    ['New segments', r.tipSegments],
  ]
    .map(([k, x]) => '<div>' + k + '<b>' + fmt(x) + '</b></div>')
    .join('')
  $('journeys13').innerHTML = table(
    [
      'Lineage',
      'Other LNs',
      'Spleen',
      'HEV offers',
      'Admitted / offers',
      'Repeat / entries',
      'Direct / next¹',
      'Via other LN²',
      'Via spleen²',
    ],
    ['T', 'B'].map((t) => {
      const get = (k) => r[k + t]
      return [
        t,
        fmt(get('elsewhere')),
        fmt(get('spleen')),
        fmt(get('offered')),
        rate(get('admit'), get('offered')),
        rate(get('returned'), get('admit')),
        rate(get('nextHere'), get('nextHere') + get('nextElsewhere')),
        fmt(get('viaNode')),
        fmt(get('viaSpleen')),
      ]
    }),
  )
}
export const legend13 = {
  '-2': '<span class="t12">● T-rich</span>　<span class="b12">● B-rich</span>　<span style="color:#ffc462">● IFZ</span>　<span style="color:#ff7c93">● T–B interface</span>　● Mixed',
  '-3': '<span style="color:#ffc462">● Tfh-like</span>　<span style="color:#ff7c93">● GC B-like</span>　<span style="color:#9bdd83">● Plasma-like</span>　Other cells retain lineage colors',
  '-4': 'Soluble antigen · saturating response',
  '-5': 'Local CXCR5 cue',
  '-6': 'Local CCR7 cue',
  '-7': 'Root-relative pseudotime · 0 to 1 within each lineage · no signal for missing coordinates',
}

export function study13(data) {
  if (!data?.summary) return
  $('studyView13').hidden = false
  const render = () => {
    const group = $('studyFilter13').value
    const list = data.summary.filter((x) =>
      group === 'controls'
        ? !['rest', 'pulse', 'earlyRest', 'earlyPulse'].includes(x.arm)
        : x.arm === group,
    )
    const sum = (key) => list.reduce((n, x) => n + x[key], 0)
    $('verdict13').textContent =
      list.length +
      ' runs · ' +
      sum('stable') +
      ' within balance limits · ' +
      sum('persistent') +
      ' terminal pairs · ' +
      sum('joint') +
      ' both'
    $('studyTable13').innerHTML = table(
      [
        'Case',
        'FRC',
        'Hours',
        'T',
        'B',
        'Repeat T / B',
        'Next T / B',
        'Peak Tfh',
        'Peak GC B',
        'Peak plasma',
        'Pair (h)',
        'Balance',
      ],
      list.map((x) => [
        x.arm,
        x.F,
        x.hours,
        fmt(x.T),
        fmt(x.B),
        rate(x.returnFractionT, 1) + ' / ' + rate(x.returnFractionB, 1),
        rate(x.nextFractionT, 1) + ' / ' + rate(x.nextFractionB, 1),
        x.peak_Tfh,
        x.peak_GCB,
        x.peak_plasma,
        fmt(x.tissue70_hours),
        x.stable ? 'Pass' : 'Miss',
      ]),
    )
  }
  $('studyFilter13').onchange = render
  render()
}
