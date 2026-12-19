import { credit } from '../v10/credit.js'
// Species correspondence is defined by the pinned one-to-one Ensembl map.
// The sample's original labels are retained solely for evaluation.
import bridge from './bridge.json' with { type: 'json' }
import { parseText, csv } from '../atlas/data.js'
export { bridge }

export const matchGroups = [
  'B',
  'CD4',
  'CD8',
  'T',
  'Plasma',
  'DC',
  'Myeloid',
  'Myeloid',
  'NK',
  'Myeloid',
  'Endothelium',
  'Stroma',
  'Stroma',
  'NK',
]
function check(ok, reason) {
  if (!ok) throw Error(reason)
}
function numeric(x) {
  check(x?.trim() && Number.isFinite(+x), 'A count or coordinate is missing or non-numeric.')
  return +x
}
export function transfer(text, { exclude = [] } = {}) {
  const { header, rows } = parseText(text)
  const index = (key) => header.indexOf(key)
  const spatial = index('x') >= 0 || index('y') >= 0
  check(!spatial || (index('x') >= 0 && index('y') >= 0), 'Include both x and y.')
  check(index('id') >= 0 && index('total') >= 0, 'Include id and total (all-gene library size).')
  const used = new Set(),
    cols = [],
    genes = []
  for (let i = 0; i < header.length; i++) {
    let j = bridge.mouse.indexOf(header[i])
    if (j < 0) j = bridge.mid.indexOf(header[i].split('.')[0])
    if (j < 0 || exclude.includes(bridge.mouse[j])) continue
    check(!used.has(j), 'Duplicate ortholog. Supply one gene column per identifier.')
    used.add(j)
    cols.push(i)
    genes.push(j)
  }
  check(cols.length >= 5, 'Need at least five matching mouse symbols or Ensembl mouse gene IDs.')
  const means = bridge.mouseMeans.map((r) => genes.map((j) => r[j]))
  const norm = (x) => Math.hypot(...x)
  const unit = means.map((row) => {
    const k = Math.max(1, norm(row))
    return row.map((a) => a / k)
  })
  const ids = new Set()
  const mapped = rows.map((row, i) => {
    const id = row[index('id')],
      sample = row[index('sample')] ?? ''
    const key = JSON.stringify([sample, id])
    check(id && !ids.has(key), 'Every sample requires unique nonempty IDs.')
    ids.add(key)
    const total = numeric(row[index('total')])
    check(Number.isSafeInteger(total) && total >= 0, 'Supply a non-negative integer library size.')
    const counts = cols.map((j) => numeric(row[j]))
    check(
      counts.every((n) => Number.isSafeInteger(n) && n >= 0) &&
        counts.reduce((a, b) => a + b, 0) <= total,
      'Invalid raw counts or total at row ' + (i + 2),
    )
    const features = counts.map((x) => Math.log1p((x * 10000) / (total || 1)))
    const base = {
      id,
      sample,
      original: row[index('cell_type')] ?? '',
      total,
      x: spatial ? numeric(row[index('x')]) : null,
      y: spatial ? numeric(row[index('y')]) : null,
      detected: counts.filter(Boolean).length,
    }
    const q = norm(features)
    if (!q || base.detected < 2) return { ...base, match: -1, reason: 'low detection' }
    const candidates = unit
      .map((r, j) => [j, r.reduce((a, b, k) => a + b * features[k], 0) / q])
      .sort((a, b) => b[1] - a[1])
    const [[match, score], [, second]] = candidates
    if (score < 0.35) return { ...base, match: -1, score, reason: 'low similarity' }
    const w = candidates.slice(0, 3).map(([j, a]) => [j, Math.exp(12 * (a - score))])
    const sum = w.reduce((a, r) => a + r[1], 0)
    const weights = w.map(([j, a]) => [j, a / sum])
    return { ...base, match, score, margin: score - second, weights }
  })
  return { rows: mapped, spatial, genes }
}
export function estimate(row, g) {
  if (!row.weights || g < 0 || g >= bridge.genes.length) return null
  return row.weights.reduce((v, [j, p]) => v + p * bridge.humanMeans[j][g], 0)
}
export function transferCSV(data) {
  const converted = data.rows.map((r) => [
    r.id,
    r.sample,
    r.x,
    r.y,
    r.original,
    r.total,
    r.detected,
    r.reason ?? 'projected',
    bridge.types[r.match] ?? '',
    r.score,
    r.margin,
    ...data.genes.map((g) => estimate(r, g)?.toFixed(5)),
    credit,
  ])
  return csv([
    [
      'id',
      'sample',
      'mouse_x',
      'mouse_y',
      'mouse_label',
      'total',
      'detected',
      'status',
      'nearest_type',
      'regularized_similarity',
      'margin',
      ...data.genes.map((g) => 'estimated_human_' + bridge.genes[g]),
      'software_credit',
    ],
    ...converted,
  ])
}
