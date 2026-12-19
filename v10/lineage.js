// Optional adult organizer-memory prior. An abstract relaxation coordinate,
// not a prenatal age. No lymphocyte coordinates, type labels or follicle scores.
import { grid8 as g, clamp, inner, radius2 } from '../organ/anatomy.js'

export function organizer(nodes, edges, scale) {
  const n = nodes.length,
    neighbors = Array.from({ length: n }, () => [])
  for (const { i, j, rest } of edges) {
    const conductance = 1 / Math.max(1, rest)
    neighbors[i].push([j, conductance])
    neighbors[j].push([i, conductance])
  }
  // Access to a lymphatic wall and perivascular mesenchyme affects encounter
  // probability. These length scales and gains are hypotheses for sensitivity analysis.
  const supply = nodes.map((a) => {
    const depth = Math.max(0, inner - Math.sqrt(radius2(a.x, a.y, a.z))) * 198
    const d = Math.min(depth, Math.max(0, g.sDist[a.i]))
    return (
      0.5 * Math.exp((-d * scale) / 15) + 0.5 * Math.exp((-Math.max(0, g.bDist[a.i]) * scale) / 18)
    )
  })
  let organizer = Float64Array.from(supply, (x) => 0.12 * x),
    inducer = new Float64Array(n)
  const total = supply.reduce((a, b) => a + b, 0)
  for (let tick = 0; tick < 40; tick++) {
    const attraction = supply.map((x, i) => x * (0.15 + organizer[i]))
    const sum = attraction.reduce((a, b) => a + b, 0)
    const next = organizer.slice()
    for (let i = 0; i < n; i++) {
      const adjacent = neighbors[i]
      let rate = 0,
        weight = 0
      for (const [j, w] of adjacent) {
        rate += w * (organizer[j] - organizer[i])
        weight += w
      }
      inducer[i] += 0.15 * ((total * attraction[i]) / Math.max(1e-9, sum) - inducer[i])
      const ltbr = inducer[i] / (0.45 + inducer[i])
      next[i] = clamp(
        organizer[i] + 0.11 * (ltbr - organizer[i]) + (0.06 * rate) / Math.max(1e-8, weight),
      )
    }
    organizer = next
  }
  const avg = organizer.reduce((a, b) => a + b, 0) / n
  for (const [i, a] of nodes.entries()) {
    a.historyLT = organizer[i]
    const s = a.state
    for (const [j, r] of s.rules.entries())
      if (r.complex === 'Ltbr') {
        s.baseline[j] *= 1 + 0.6 * (organizer[i] - avg)
        s.expression[j] = s.baseline[j]
      }
  }
  return {
    model: 'LTi/LTo effective history',
    mean: avg,
    min: Math.min(...organizer),
    max: Math.max(...organizer),
  }
}
