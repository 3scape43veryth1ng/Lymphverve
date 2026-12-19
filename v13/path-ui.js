import { $, save, table } from '../atlas/utils.js'
import { csv } from '../atlas/data.js'
import { credit } from '../v10/credit.js'
import { profiles } from './biology.js'

const fixed = (x) => (x == null ? '—' : x.toFixed(3))
const hour = (t) => +(t / 60).toFixed(2)
export function series(run, id) {
  const db = run.referenceData || profiles
  return run.snapshots.map((frame) => {
    const i = frame.rows.findIndex((a) => a[0] === id)
    if (i < 0) return null
    const a = frame.rows[i],
      d = frame.details[i],
      ref = db.profiles[d[0]]
    const point = run.geometry.slots[a[2]]
      .slice(0, 3)
      .map((v) => +((v * frame.scale) / 0.36).toFixed(3))
    return {
      minute: frame.minute,
      cell: id,
      clone: a[3],
      parent: d[12],
      generation: a[4],
      source: a[6],
      visits: a[5],
      entryMinute: d[13],
      type: ref[1],
      state: d[1],
      region: d[2],
      atlasIndex: d[0],
      rootDistance: d[10],
      pseudotime: d[11],
      x: point[0],
      y: point[1],
      z: point[2],
      ...Object.fromEntries(run.markers.map((k, j) => [k, a[j + 8]])),
    }
  })
}
export function findExample(frame, origin) {
  const matches = frame.rows
    .map((a, i) => [a, frame.details[i]])
    .filter(
      ([a, d]) =>
        d[11] != null &&
        (origin === 'response'
          ? a[9] > 0.01 || d[1] !== 'Naive'
          : origin === 'return'
            ? a[5] > 1
            : a[6] === origin && a[5] === 1),
    )
  if (!matches.length) return null
  matches.sort(([a, r], [b, s]) => Math.abs(s[11] - s[10]) - Math.abs(r[11] - r[10]) || a[0] - b[0])
  return matches[0][0][0]
}
export function trajectory(run, frame, id) {
  const el = $('path13')
  el.hidden = !run.cfg.early
  if (el.hidden) return
  const records = series(run, id)
  const seen = records.filter(Boolean)
  $('pathMessage13').textContent = ''
  $('savePath13').disabled = !seen.length
  $('pathName13').textContent = seen.length
    ? 'Cell ' + id + ' · ' + seen[0].type + ' · ' + seen[0].source + ' · clone ' + seen[0].clone
    : 'Select a lymphocyte'
  $('pathTable13').innerHTML = ''
  $('pathChart13').replaceChildren()
  $('savePath13').onclick = null
  if (!seen.length) return
  const keys = Object.keys(seen[0])
  $('savePath13').onclick = () =>
    save(
      'Lymphverve-cell-' + id + '.csv',
      csv([['credit', ...keys], ...seen.map((x) => [credit, ...keys.map((k) => x[k] ?? '')])]),
    )
  $('pathTable13').innerHTML = table(
    ['Hour', 'Visit', 'State', 'Region', 'Pseudotime', 'Cd69', 'Bcl6', 'Mki67'],
    seen.map((x) => [
      hour(x.minute),
      x.visits,
      x.state,
      x.region,
      fixed(x.pseudotime),
      fixed(x.Cd69),
      fixed(x.Bcl6),
      fixed(x.Mki67),
    ]),
  )
  const end = Math.max(1, run.snapshots.at(-1).minute)
  const x = (m) => 34 + (565 * m) / end,
    y = (v) => 100 - 83 * v
  let svg =
    '<svg viewBox="0 0 628 130" width="100%" aria-label="Cell signals over elapsed hours" role="img" font-size="11" fill="#9fb4c8">'
  for (const v of [0, 0.5, 1])
    svg +=
      '<text x="5" y="' +
      (y(v) + 4) +
      '">' +
      v +
      '</text><path stroke="#304257" d="M34 ' +
      y(v) +
      'h565"/>'
  for (const t of [0, end / 2, end])
    svg += '<text text-anchor="middle" x="' + x(t) + '" y="120">' + hour(t) + ' h</text>'
  svg += '<path stroke="#8798ab" d="M' + x(frame.minute) + ' 9v95"/>'
  for (const [k, c] of [
    ['pseudotime', '#57e6d0'],
    ['Cd69', '#b89bff'],
  ]) {
    records.forEach((r, i) => {
      if (r?.[k] == null) return
      const prev = records[i - 1]
      if (prev?.[k] != null && prev.visits === r.visits)
        svg +=
          '<path stroke="' +
          c +
          '" stroke-width="2" d="M' +
          x(prev.minute) +
          ' ' +
          y(prev[k]) +
          ' L' +
          x(r.minute) +
          ' ' +
          y(r[k]) +
          '"/>'
      svg += '<circle fill="' + c + '" cx="' + x(r.minute) + '" cy="' + y(r[k]) + '" r="3"/>'
    })
  }
  $('pathChart13').innerHTML = svg + '</svg>'
  const selected = records[run.snapshots.indexOf(frame)]
  $('pathMessage13').textContent =
    'Reference ' +
    fixed(seen[0].rootDistance) +
    ' · ' +
    (selected
      ? 'current ' +
        fixed(selected.pseudotime) +
        ' · ' +
        selected.state +
        (selected.entryMinute != null ? ' · HEV entry at ' + hour(selected.entryMinute) + ' h' : '')
      : 'absent from this frame') +
    (seen[0].parent ? ' · parent ' + seen[0].parent : '')
}
