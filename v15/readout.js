// Read-only spatial comparisons. No dependency from the simulator to this module.
import { observed, s } from '../v14/model.js'
export const composition = ['B fraction', 'T fraction', 'GC-like fraction']
function correlation(a, b) {
  let x = 0,
    y = 0,
    xx = 0,
    xy = 0,
    yy = 0
  for (let i = 0; i < a.length; i++) {
    x += a[i]
    y += b[i]
    xx += a[i] ** 2
    xy += a[i] * b[i]
    yy += b[i] ** 2
  }
  const n = a.length,
    d = (n * xx - x * x) * (n * yy - y * y)
  return d > 0 ? (n * xy - x * y) / Math.sqrt(d) : null
}
export function score(m) {
  const b = new Float64Array(s.xy.length),
    t = b.slice(),
    gc = b.slice()
  let n = 0
  for (let h = 0; h < m.rows.length; h++) {
    if (!m.alive[h]) continue
    const i = m.spot[h],
      g = m.g[h]
    if (g === 0 || g === 5) b[i]++
    if (g >= 1 && g <= 4) t[i]++
    if (g === 0 && (m.profile(h)?.state ?? m.data.states[m.type[h]]) === 'GC') {
      gc[i]++
      n++
    }
  }
  const fields = [b, t, gc]
  for (const f of fields) for (let i = 0; i < f.length; i++) f[i] /= m.density[i] || 1
  return {
    fields,
    counts: n,
    values: [correlation(b, observed.B), correlation(t, observed.T), correlation(gc, observed.GC)],
  }
}
