import raw from './atlas.json' with { type: 'json' }
export const atlas = raw
export const phenotypes = ['Ccl19hi TRC', 'Ccl19lo TRC', 'MRC', 'FDC']
export const markers = ['Cxcl13', 'Ccl21a', 'Ccl19', 'Cr2', 'Tnfsf11', 'Mfge8']
export const profile = phenotypes.map((p) =>
  markers.map((g) => raw.atlas[p][g] / Math.max(...phenotypes.map((q) => raw.atlas[q][g]))),
)
export const contrast = markers.slice(0, 3).map((g) => Math.sqrt(raw.spatial[g].ratio))
const sat = (x) => Math.min(1, Math.max(0, x))
const hill = (x, k, n) => x ** n / (x ** n + k ** n)
export function initStroma(c) {
  c.w = [0, 1, 0, 0]
  c.lt = 0
  c.tnf = 0
  c.mature = 0
  c.niche = 0
  c.sub = 1
  c.program = 0
}
// All stromal nodes start with identical Ccl19lo-like profiles. The state
// simplex describes phenotype fractions, not proven transdifferentiation.
export function develop(c, b, t, lt, cfg, dt) {
  const smoothing = (tau) => 1 - Math.exp(-dt / tau)
  // Proximity and recent B CXCR5 occupancy are proxies for membrane LT.
  const contact = lt / (lt + (cfg.processLT ? 0 : t) + 1.6)
  c.lt += smoothing(52) * (sat(cfg.feedback * contact) - c.lt)
  c.tnf += smoothing(70) * (sat((cfg.tnf * b) / (b + 4)) - c.tnf)
  const decision = hill(c.lt, 0.44, 7)
  c.niche += smoothing(96) * (decision - c.niche)
  const gate = cfg.fdc * hill(c.lt, 0.49, 5) * hill(c.tnf, 0.55, 4)
  // MRC-like -> FDC-like. Opposing loss when LT/TNF support is absent.
  const m = c.w[2],
    f = c.w[3]
  const toF = (dt * gate * m) / 115
  const loss = (dt * (1 - gate) * f) / 340
  const newF = sat(f + toF - loss)
  const support = c.niche * (1 - newF)
  const newM = Math.min(1 - newF, Math.max(0, m - toF + loss + smoothing(70) * (support - m)))
  const trc = 1 - newF - newM
  const h = (trc * (1 - c.niche) * t) / (t + 2)
  c.w[0] = h
  c.w[1] = trc - h
  c.w[2] = newM
  c.w[3] = newF
  c.focus = c.niche
  c.sub = newF >= 0.5 ? 3 : c.w.indexOf(Math.max(h, trc - h, newM))
}
export function emit(node, donor, cfg) {
  const w = donor.w
  for (let k = 0; k < markers.length; k++) {
    let level = 0
    for (let i = 0; i < 4; i++) level += w[i] * profile[i][k]
    // Region measurements affect only aggregate gain. No coordinates.
    const gain = k < 3 && cfg.spatial ? contrast[k] ** (2 * (w[2] + w[3]) - 1) : 1
    node.rna[4 + k] =
      (level * gain) / (k < 3 && cfg.spatial ? Math.max(contrast[k], 1 / contrast[k]) : 1)
  }
}
