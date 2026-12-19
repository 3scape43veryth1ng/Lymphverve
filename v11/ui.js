import { hexes } from '../v10/pair.js'
import { credit } from '../v10/credit.js'
import { $, go, save } from '../atlas/utils.js'
import { csv } from '../atlas/data.js'
import { radius2 } from '../organ/anatomy.js'

const pct = (n) => (Number.isFinite(n) ? (100 * n).toFixed(2) + '%' : '—')
const num = (n) => (Number.isFinite(n) ? n.toLocaleString('en-US') : '—')
const list = (id, items) =>
  ($(id).innerHTML = items
    .map(([label, v]) => '<div class="row11"><span>' + label + '</span><b>' + v + '</b></div>')
    .join(''))
const seed = (r) => [r.F, r.P, r.M].join('-')
const colors = { 10: '#ffb479', 11: '#55e2d2' }
const names = { 10: 'Legacy', 11: 'Open' }
function chart(title, rows, indicator, unit) {
  const curves = rows.map((row) => row.series.map((v) => indicator(v, row.series[0])))
  const low = Math.floor(Math.min(0, ...curves.flat()) * 10) / 10,
    high = Math.max(1, Math.ceil(Math.max(0, ...curves.flat()) * 10) / 10)
  const x = (i) => 51 + (283 * i) / 36,
    y = (v) => 14 + (107 * (high - v)) / (high - low)
  const label = (x, y, value, anchor = 'end') =>
    '<text x="' +
    x +
    '" y="' +
    y +
    '" text-anchor="' +
    anchor +
    '" fill="#98afc6" font-size="11">' +
    value +
    '</text>'
  const ticks = [high, (high + low) / 2, low]
    .map(
      (v) =>
        label(45, y(v) + 4, +v.toFixed(1) + unit) +
        '<path d="M51 ' +
        y(v) +
        'h283" stroke="#253952"/>',
    )
    .join('')
  const paths = curves
    .map(
      (curve, k) =>
        '<polyline fill="none" stroke="' +
        colors[rows[k].version] +
        '" stroke-width="2" points="' +
        curve.map((v, i) => [x(i), y(v)].join(',')).join(' ') +
        '"/>',
    )
    .join('')
  const end = rows
    .map(
      (r, i) =>
        '<span style="color:' +
        colors[r.version] +
        '">' +
        names[r.version] +
        ' ' +
        +curves[i].at(-1).toFixed(2) +
        unit +
        '</span>',
    )
    .join('　')
  return (
    '<div class="plot11"><h3>' +
    title +
    '</h3><div style="font:12px Plex">' +
    end +
    '</div><svg role="img" aria-label="' +
    title +
    '" viewBox="0 0 350 149">' +
    ticks +
    paths +
    [0, 2, 4, 6].map((h) => label(x(6 * h), 140, h + ' h', 'middle')).join('') +
    '</svg></div>'
  )
}

function showChecks(rows) {
  const checks = JSON.parse($('checks11').textContent)
  const extra = JSON.parse($('long11').textContent)
  const render = (id, columns, data) => {
    $(id).innerHTML =
      '<table><thead><tr>' +
      columns.map((c) => '<th>' + c + '</th>').join('') +
      '</tr></thead><tbody>' +
      data.map((row) => '<tr>' + row.map((x) => '<td>' + x + '</td>').join('') + '</tr>').join('') +
      '</tbody></table>'
  }
  const primary = rows.filter((r) => seed(r) === '301-301-301')
  if (checks?.experiments?.length === 3 && primary.length === 2) {
    const control = (version) => {
      const [N, , , volume, entered, exited] = primary.find((r) => r.version === version).series[12]
      return { N, volume, entered, exited }
    }
    const outcome = (name) => checks.experiments.find((r) => r.name === name).records.at(-1)
    const table = [
      ['Legacy', control(10)],
      ['Legacy · no exit multiplier', outcome('legacyNoMultiplier')],
      ['Open', control(11)],
      ['Open · no HEV arrest', outcome('noHoming')],
      ['Open · no S1PR1', outcome('noS1PR1')],
    ]
    render(
      'controlRows11',
      ['Condition', 'Admitted', 'Exited', 'Count', 'Relative volume'],
      table.map(([k, v]) => [k, num(v.entered), num(v.exited), num(v.N), pct(v.volume)]),
    )
    $('ctrl11').hidden = false
  }
  if (extra?.endHours) {
    render(
      'late11',
      ['Hour', 'Count', 'T', 'B', 'Relative volume', 'Tissue pair', 'Whole pair'],
      extra.endHours.map((r) => [
        num(r.hour),
        num(r.N),
        num(r.T),
        num(r.B),
        pct(r.volume),
        num(r.pairMinutes) + ' min',
        num(r.wholeMinutes) + ' min',
      ]),
    )
    if (extra.intervals?.length) {
      render(
        'turnover11',
        ['Hours', 'Cells', 'Admitted', 'Exited', 'Net', 'Sinus exposure', 'Exits per sinus hour'],
        extra.intervals.map((i) => [
          num(i.startHour) + '–' + num(i.endHour),
          i.lineage === 'B' ? 'B' : 'T',
          num(i.admitted),
          num(i.captured),
          (i.net > 0 ? '+' : '') + num(i.net),
          pct(i.sinusFraction),
          num(i.exitsPerSinusHour),
        ]),
      )
      $('interval11').hidden = false
    }
    $('extra11').hidden = false
  }
}

function experiments() {
  const study = JSON.parse($('balance11').textContent)
  const rows = study?.archive ?? []
  if (!rows.length) {
    $('status11').textContent =
      'The live ledger is available above. To load saved experiments, run the six-hour audit in HOMEOSTASIS.md and rebuild.'
    for (const k of ['export11', 'seed11', 'sections11']) $(k).hidden = true
    return
  }
  showChecks(rows)
  const before = JSON.parse($('legacyHex11').textContent)
  const after = JSON.parse($('hex10').textContent)
  const hasOpen = JSON.parse($('seeds10').textContent)?.config?.homeostasis
  const keys = [...new Set(rows.map(seed))]
  const options = keys.map((k) => {
    const [f, p, m] = k.split('-')
    return new Option('F ' + f + '  /  P ' + p + '  /  M ' + m, k)
  })
  $('seed11').replaceChildren(...options)
  const draw = () => {
    const group = rows.filter((r) => seed(r) === $('seed11').value)
    const key = $('seed11').value
    const hour = +$('time11').value
    $('compare11').hidden = !(
      hasOpen &&
      before?.[key]?.[hour] &&
      after?.[key]?.[hour] &&
      group.length === 2 &&
      group.every((r) => r.zoning?.[hour])
    )
    if (!$('compare11').hidden) {
      $('hour11').textContent = hour + ' h'
      hexes($('prior11'), before[key][hour])
      hexes($('next11'), after[key][hour])
      for (const r of group) {
        const [inner, outer, bc, tc, fdc] = r.zoning[hour]
        list(r.version === 10 ? 'oldZone11' : 'newZone11', [
          ['B among inner / outer thirds', pct(inner) + ' / ' + pct(outer)],
          ['T-rich / B-rich components', num(tc) + ' / ' + num(bc)],
          ['FDC-like cells', num(fdc)],
          ['Tissue pair streak', num(r.series[hour * 6][6]) + ' min'],
        ])
      }
    }
    $('status11').textContent =
      'Recorded, unstimulated runs · FRC / placement / motion · 252 µm · ' +
      [...new Set(rows.map((r) => r.version))]
        .map((v) => {
          const selected = rows.filter((a) => a.version === v)
          return (
            names[v] +
            ' model met both criteria in ' +
            selected.filter((a) => a.joint).length +
            ' of ' +
            selected.length +
            ' runs'
          )
        })
        .join(' · ')
    $('charts11').innerHTML =
      chart('Total count change', group, (p, q) => 100 * (p[0] / q[0] - 1), '%') +
      chart('Volume change', group, (p) => 100 * (p[3] - 1), '%') +
      chart('B-rich pair persistence', group, (p) => p[6], ' min')
    $('verdict11').innerHTML = group
      .map(
        (r) =>
          '<span style="color:' +
          colors[r.version] +
          '">' +
          names[r.version] +
          '</span>' +
          ['balance', 'pair', 'joint']
            .map(
              (k) =>
                '<span class="' +
                (r[k] ? 'ok11' : 'no11') +
                '">' +
                k +
                ' ' +
                (r[k] ? 'pass' : 'fail') +
                '</span>',
            )
            .join(''),
      )
      .join('')
  }
  $('time11').oninput = draw
  $('seed11').onchange = draw
  $('export11').onclick = () =>
    save(
      'homeostasis.csv',
      csv([
        [
          'version',
          'F',
          'P',
          'M',
          'min',
          'N',
          'T',
          'B',
          'relative_volume',
          'entered',
          'exited',
          'tissue70_min',
          'all70_min',
          'credit',
        ],
        ...rows.flatMap((r) =>
          r.series.map((p, i) => [r.version, r.F, r.P, r.M, i * 10, ...p, credit]),
        ),
      ]),
    )
  $('sections11').onclick = () => {
    go('net10')
    if ([...$('before10').options].some((o) => o.value === $('seed11').value)) {
      $('before10').value = $('seed11').value
      $('before10').onchange()
    }
    $('archiveTitle11').scrollIntoView({ block: 'center' })
  }
  draw()
}
export function balanceDashboard() {
  experiments()
  $('back11').onclick = () => go('organ')
  $('settings11').onclick = () => {
    go('net10')
    $('traffic11').focus()
  }
  let latest
  const draw = () => {
    const f = latest
    if (!f || $('home11').hidden) return
    const m = f.stat,
      open = f.cfg.homeostasis
    $('state11').textContent =
      'Live snapshot · ' +
      (open ? 'Open boundaries' : 'Legacy v10') +
      ' · ' +
      (f.time / 60).toFixed(1) +
      ' min · ' +
      f.cfg.length +
      ' µm · ' +
      (f.cfg.antigen ? 'antigen input' : 'unstimulated')
    $('live11').innerHTML = [
      [f.packet > 1 ? 'Particles' : 'Tissue cells', num(m.N)],
      ['Net change', num(m.entered - m.exited)],
      ['Relative volume', pct(m.volume)],
      ['HEV entries', num(m.entered)],
      ['Sinus exits', num(m.exited)],
    ]
      .map(([k, v]) => '<div>' + k + '<b>' + v + '</b></div>')
      .join('')
    list(
      'in11',
      open
        ? [
            ['Offered / arrested', num(m.offered) + ' / ' + num(m.arrested)],
            ['Waiting / expired', num(m.waiting) + ' / ' + num(m.expired)],
            ['Overflow / returned', num(m.overflow) + ' / ' + num(m.returned)],
            ['Admitted T / B', num(m.enteredT) + ' / ' + num(m.enteredB)],
            [
              'Mean wait of admitted',
              m.entered ? (m.waitSeconds / m.entered).toFixed(0) + ' s' : '—',
            ],
          ]
        : [
            ['One-pass admissions', num(m.entered)],
            ['Waiting pockets', 'Disabled'],
          ],
    )
    list(
      'out11',
      open
        ? [
            ['Exit attempts / captured', num(m.sinusProbes) + ' / ' + num(m.exited)],
            ['Captured T / B', num(m.exitedT) + ' / ' + num(m.exitedB)],
            [
              'Sinus time T / B',
              pct(m.exposureT / m.personT) + ' / ' + pct(m.exposureB / m.personB),
            ],
            ['Flow capture probability', m.time_s ? pct(m.flowCapture) : '—'],
            ['Tissue budget residual', num(m.N - f.initial.N - m.entered + m.exited)],
          ]
        : [
            ['Immediate exits', num(m.exited)],
            ['Legacy volume floor', '97.0299%'],
          ],
    )
    const cells = f.rows
      .filter((r) => r[1] < 2)
      .map((r) => [radius2(r[2] / f.scale, r[3] / f.scale, r[4] / f.scale), r[1]])
      .sort((a, b) => a[0] - b[0])
    const n = Math.floor(cells.length / 3),
      fraction = (rows) => pct(rows.reduce((s, v) => s + v[1], 0) / rows.length)
    const streak = (m) => (m ? m[1].minutes + ' min' : '—')
    list('zone11', [
      [
        'B among inner / outer thirds',
        n ? fraction(cells.slice(0, n)) + ' / ' + fraction(cells.slice(-n)) : '—',
      ],
      ['FDC-like cells', num(f.rows.filter((r) => r[1] === 4 && r[21] >= 0.5).length)],
      ['Tissue pair streak', streak(f.tissue)],
      ['Whole pair streak', streak(f.assay)],
      ['Germinal centers', 'Unmodeled'],
    ])
  }
  document.querySelector('[data-tab=home11]').addEventListener('click', draw)
  return (f) => {
    latest = f
    draw()
  }
}
