import { roleOf, upper, roles, isSpatial } from './data.js'
import { profile } from '../follicle/stroma.js'
import visium from '../boundary/spatial.json' with { type: 'json' }
export const subtypes = ['high', 'low', 'MRC', 'FDC']
export const ligands = ['Cxcl13', 'Ccl19', 'Ccl21a']
export const defaults = {
  w19: visium.weights.Ccl19,
  bShare: 0.421 / 0.966,
  ligands: {
    Cxcl13: profile.map((v) => v[0]),
    Ccl19: profile.map((v) => v[2]),
    Ccl21a: profile.map((v) => v[1]),
  },
}
const cp = (d) => ['counts', 'cp', 'log'].includes(d.norm)
const sum = (a) => a.reduce((x, y) => x + y, 0)
const mean = (a) => (a.length ? sum(a) / a.length : null)
const avg = (v, k) => mean(v.map((x) => x[k]).filter(Number.isFinite))
const scaled = (a) => a.map((x) => x / Math.max(...a))
const mix = (x, y, w) => (w === 1 ? y : w === 0 ? x : x + (y - x) * w)
const quantile = (a, f) => {
  let k = (a.length - 1) * f
  return mix(a[Math.floor(k)], a[Math.ceil(k)], k % 1)
}
export function summarize(d) {
  const groups = {}
  for (const r of d.rows) {
    const k = roleOf(d, r.label)
    const g = (groups[k] ??= { n: 0, sums: d.genes.map(() => 0) })
    g.n += r.n
    for (let j = 0; j < g.sums.length; j++) g.sums[j] += r.v[j] * r.n
  }
  return Object.fromEntries(
    Object.entries(groups).map(([k, g]) => [
      k,
      { n: g.n, values: Object.fromEntries(d.genes.map((v, j) => [upper(v), g.sums[j] / g.n])) },
    ]),
  )
}
function perGene(list) {
  const keys = new Set(list.flatMap((r) => Object.keys(r)))
  return Object.fromEntries(Array.from(keys, (k) => [k, avg(list, k)]))
}
// Aggregate samples equally after grouping cells *within* each sample.
export function reference(ds) {
  const ref = ds
    .filter((d) => !isSpatial(d) && cp(d) && d.active && d.species === 'mouse')
    .map(summarize)
  const out = {}
  for (const k of roles) {
    const hits = ref.map((s) => s[k]?.values).filter(Boolean)
    if (hits.length) out[k] = perGene(hits)
  }
  return out
}
export function spatialWeight(d) {
  if (d.kind !== 'spot' || !cp(d) || d.rows.length < 12) return null
  const ids = 'Cd79a Cd79b Ms4a1 Cd3d Cd3e Trac Ccl19 Ccl21a'.split(' ').map((g) => d.index[upper(g)])
  if (ids.some((i) => i === undefined)) return null
  const x = d.rows.map((r) => ids.map((i) => r.v[i])),
    b = x.map((a) => mean(a.slice(0, 3))),
    t = x.map((a) => mean(a.slice(3, 6)))
  const mb = mean(b),
    mt = mean(t)
  if (!mb || !mt) return null
  const s = b.map((v, i) => v / mb - t[i] / mt),
    sorted = [...s].sort((a, b) => a - b)
  const l = quantile(sorted, 0.25),
    h = quantile(sorted, 0.75)
  if (l >= h) return null
  const lo = x.filter((_, i) => s[i] <= l),
    hi = x.filter((_, i) => s[i] >= h)
  const deltas = [6, 7].map((j) => {
    const a = avg(lo, j),
      b = avg(hi, j)
    return (a - b) / (a + b)
  })
  if (!deltas.every((v) => Number.isFinite(v) && v >= 0) || !sum(deltas)) return null
  return { w19: deltas[0] / sum(deltas), deltas, n: [lo.length, hi.length] }
}
export function calibrate(ds, settings) {
  const { blend, bt, frc, spatial } = settings
  if (!Number.isFinite(blend) || blend < 0 || blend > 1) throw Error('Mixture outside range')
  const sources = ds.filter((d) => d.species === 'mouse' && d.active)
  const btRefs = [],
    weights = [],
    ligandRefs = Object.fromEntries(ligands.map((k) => [k, []]))
  for (const d of sources) {
    const sw = spatialWeight(d)
    if (sw) weights.push({ key: d.key, ...sw })
    if (!d.typed || d.kind === 'spot') continue
    const p = summarize(d)
    if (p.B && p.T && d.weighted && p.B.n + p.T.n >= 20)
      btRefs.push({ key: d.key, share: p.B.n / (p.B.n + p.T.n), B: p.B.n, T: p.T.n })
    if (isSpatial(d) || d.norm === 'none') continue
    for (const g of ligands) {
      const a = subtypes.map((k) => p[k]?.values[upper(g)])
      if (a.every(Number.isFinite) && Math.max(...a) > 0)
        ligandRefs[g].push({ key: d.key, values: scaled(a) })
    }
  }
  const target = {
    bShare: mean(btRefs.map((v) => v.share)),
    w19: mean(weights.map((v) => v.w19)),
    ligands: {},
  }
  const parameters = {}
  if (bt && btRefs.length && blend > 0) parameters.bShare = mix(defaults.bShare, target.bShare, blend)
  if (spatial && weights.length && blend > 0) parameters.w19 = mix(defaults.w19, target.w19, blend)
  for (const g of ligands) {
    const all = ligandRefs[g]
    if (!all.length) continue
    target.ligands[g] = subtypes.map((_, j) => mean(all.map((v) => v.values[j])))
    if (frc && blend > 0) {
      parameters.ligands ??= { ...defaults.ligands }
      parameters.ligands[g] = target.ligands[g].map((x, i) => mix(defaults.ligands[g][i], x, blend))
    }
  }
  return { parameters, target, btRefs, weights, ligandRefs }
}
export const panels = {
  B: 'CD79A CD79B MS4A1 CD19',
  T: 'CD3D CD3E TRAC',
  DC: 'ITGAX FLT3 ZBTB46 XCR1 SIGLECH CLEC10A LY75',
  Mac: 'CSF1R LYZ2 FCGR1 ADGRE1 CD68 C1QA',
  NK: 'NCR1 KLRB1C NKG7 PRF1',
  FRC: 'PDPN COL1A1 COL3A1 DCN',
  LEC: 'LYVE1 PROX1 FLT4',
  BEC: 'VWF PLVAP EMCN',
}
// Nonnegative coordinate descent on the shared, row-scaled marker panel.
// The returned mixture is a transcriptional proxy restricted to modeled references.
export function predictor(d, ref) {
  if (!cp(d) || d.species !== 'mouse' || d.typed || d.kind !== 'spot') return null
  let keys = Object.keys(panels).filter((k) => ref[k])
  const panel = (k) =>
    panels[k]
      .split(' ')
      .filter(
        (g) => d.index[g] != null && keys.every((r) => Number.isFinite(ref[r][g])) && ref[k][g] > 0,
      )
  // Drop poorly covered references first to retain compatible samples.
  keys = keys.filter(
    (k) => panels[k].split(' ').filter((g) => d.index[g] != null && ref[k][g] > 0).length >= 2,
  )
  while (keys.length >= 2 && keys.some((k) => panel(k).length < 2)) {
    const all = keys.flatMap((k) => panels[k].split(' ')).filter((g) => d.index[g] != null)
    const least = keys
      .map((k) => ({ k, n: all.filter((g) => Number.isFinite(ref[k][g])).length }))
      .sort((a, b) => a.n - b.n)[0]
    if (least.n === all.length) break
    keys = keys.filter((k) => k !== least.k)
  }
  keys = keys.filter((k) => panel(k).length >= 2)
  if (keys.length < 2) return null
  const genes = keys.flatMap(panel),
    ids = genes.map((g) => d.index[g])
  const scale = genes.map((g) => Math.max(...keys.map((k) => ref[k][g])))
  const A = keys.map((k) => genes.map((g, j) => ref[k][g] / scale[j]))
  const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0)
  const G = A.map((a) => A.map((b) => dot(a, b)))
  const rank = G.map((a) => a.slice())
  for (let i = 0; i < keys.length; i++) {
    if (rank[i][i] < 1e-7) return null
    for (let j = i + 1; j < keys.length; j++) {
      const k = rank[j][i] / rank[i][i]
      for (let h = i; h < keys.length; h++) rank[j][h] -= k * rank[i][h]
    }
  }
  function fit(row) {
    const y = ids.map((l, i) => row.v[l] / scale[i]),
      mag = dot(y, y)
    if (!mag) return { fractions: { Unk: 1 }, error: null }
    const b = A.map((a) => dot(a, y)),
      w = keys.map(() => 0)
    for (let r = 0; r < 100; r++) {
      let delta = 0
      for (let j = 0; j < w.length; j++) {
        const prev = w[j]
        w[j] = Math.max(0, prev + (b[j] - dot(G[j], w)) / G[j][j])
        delta = Math.max(delta, Math.abs(w[j] - prev))
      }
      if (delta < 1e-8) break
    }
    const total = sum(w)
    const error = Math.min(
      1,
      Math.sqrt(sum(y.map((v, i) => (v - sum(w.map((a, j) => a * A[j][i]))) ** 2)) / mag),
    )
    return {
      error,
      fractions:
        !total || error > 0.8 ? { Unk: 1 } : Object.fromEntries(keys.map((k, j) => [k, w[j] / total])),
    }
  }
  return { keys, genes, fit }
}
export function spatialView(d, ref) {
  const pred = predictor(d, ref)
  const items = d.rows.map((r) => {
    const v = pred ? pred.fit(r) : { fractions: { [roleOf(d, r.label)]: 1 }, error: null }
    return { x: r.x, y: r.y, label: r.label, id: r.id, weights: v.fractions, err: v.error, values: r.v }
  })
  return {
    items,
    pred,
    support: Object.values(d.mapping),
    kind: d.kind,
    metric: pred ? 'RNA mixture' : d.typed ? 'Input labels' : 'Unlabeled',
    unit: d.unit,
    genes: d.genes,
    index: d.index,
    norm: d.norm,
  }
}
