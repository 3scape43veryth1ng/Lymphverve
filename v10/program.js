import { clamp } from '../organ/anatomy.js'
import { types } from './registry.js'
export const activity = (x, k = 1) => x / (k + x)
const change = (seconds, tau) => -Math.expm1(-seconds / tau)
const unit = (x) => clamp(x, 0, 1)
export function makeState(a, registry, ref, options) {
  const type = types[a.t],
    rules = registry.byType[type],
    n = rules.length
  const names = new Set(rules.flatMap((r) => Object.keys(r.effects)))
  const transcripts = new Set([
    ...names,
    'Cxcr5',
    'Ccr7',
    'IL2',
    'IFNG',
    'IL4',
    'IL13',
    'IL17A',
    'CD40L',
    'CD80',
    'pMHC',
    'LT',
    'Activation',
    'Differentiation',
    'Prox1',
    'Lyve1',
  ])
  const zero = () => Object.fromEntries([...transcripts].map((k) => [k, 0]))
  const s = (a.state = {
    type,
    rules,
    names: [...names],
    rna: zero(),
    protein: zero(),
    drive: zero(),
    surface: new Float64Array(n).fill(1),
    occ: new Float64Array(n),
    total: new Float64Array(n),
    inputs: new Float64Array(n),
    expression: new Float64Array(n),
    strength: new Float64Array(n),
    local: new Float64Array(registry.contacts.length),
    extra: [0, 0, 0],
    baseline: new Float64Array(n),
    age: 0,
    last: 0,
    adhesion: 0,
    activation: 0,
  })
  for (let j = 0; j < n; j++) {
    const r = rules[j]
    let gain = r.gain
    // Shrink the geometric receptor capacity toward its prior. Non-detections are missing.
    for (const gene of r.receptor) {
      const x = ref[type]?.[gene.toUpperCase()]
      const max = Math.max(0, ...types.map((t) => ref[t]?.[gene.toUpperCase()] ?? 0))
      if (x > 0 && max > 0) gain *= Math.pow(0.7 + 0.3 * Math.sqrt(x / max), 1 / r.receptor.length)
    }
    s.expression[j] = s.baseline[j] = gain * (options.sensitivity?.[r.complex] ?? 1)
  }
  if (type === 'LEC') {
    s.protein.Prox1 = s.rna.Prox1 = s.protein.Lyve1 = s.rna.Lyve1 = 1
    Object.assign(s, { density: 1, diameter: 1, permeability: 1, birth: 0, death: 0 })
  }
  if (type === 'B') s.protein.LT = s.rna.LT = 0.75
  a.stick = a.stiffness = 1
  return s
}
export function sense(a, dt, options) {
  const s = a.state,
    { rules, inputs, occ, total, surface, drive, expression, protein } = s
  total.fill(0)
  for (const key of s.names) drive[key] = 0
  for (let j = 0; j < rules.length; j++) {
    const r = rules[j],
      f = r.field
    const v = f
      ? f.c[a.i] + (r.ligand === 'CCL21' ? 0.26 * f.bound[a.i] : 0)
      : r.signal.mode === 'force'
        ? Math.abs(a.traction || 0) + Math.hypot(a.fx, a.fy, a.fz)
        : s.local[r.signal.index]
    inputs[j] = v
    total[r.group] += v / r.kd
  }
  s.extra.fill(0)
  for (let j = 0; j < rules.length; j++) {
    const r = rules[j],
      q = r.group,
      den = 1 + total[q]
    const ratio = inputs[j] / r.kd / den
    const available = surface[q]
    occ[j] += change(dt, r.bindSeconds ?? 10) * (ratio - occ[j])
    const gain = expression[j] * available
    const bound = (s.strength[j] = gain * occ[j])
    for (const [k, w] of r.outputs) {
      let v = w * bound
      if (k === 'Identity' && r.via)
        for (const mediation of r.via) v *= 1 - (options.block?.[mediation] ?? 0)
      drive[k] += v * (1 - (options.block?.[k] ?? 0))
    }
    if (
      r.taxis &&
      r.field &&
      r.ligand !== 'CXCL13' &&
      r.ligand !== 'CCL19' &&
      r.ligand !== 'CCL21'
    ) {
      const weight = (r.taxis * gain) / (r.kd * den)
      for (let d = 0; d < 3; d++) s.extra[d] += weight * r.field.gradient[d][a.i]
    }
    if (r.first) {
      const internal = activity(total[q]) / (r.internalSeconds ?? 130)
      const recycle = 1 / (r.recycleSeconds ?? 58)
      surface[q] +=
        change(dt, 1 / (internal + recycle)) * (recycle / (internal + recycle) - surface[q])
    }
  }
  // Fast pathway states have separate time constants from RNA and protein.
  for (const k of s.names) {
    s[k] = (s[k] ?? 0) + change(dt, 35) * (clamp(drive[k], -1, 1) - (s[k] ?? 0))
  }
  const transcribe = (gene, x, tau = 240, translation = 420) => {
    const v = s.rna[gene] + change(dt, tau) * (unit(x) - s.rna[gene])
    s.rna[gene] = v
    protein[gene] += change(dt, translation) * (v - protein[gene])
  }
  for (const k of s.names) transcribe(k, s[k])
  // Activation is a dynamic, coarse-grained response, not a clonotype or an imposed fate.
  if (a.t === 0 || a.t === 1) {
    const input =
      a.t === 0
        ? ((s.TCR || 0) * activity(s.Costim || 0, 0.08)) / (1 + 3 * (s.Checkpoint || 0))
        : (s.BCR || 0) * (0.18 + 0.82 * activity(s.Help || 0, 0.08))
    transcribe('Activation', input, 110, 260)
    s.activation = protein.Activation
    transcribe(
      'Differentiation',
      s.activation * activity((s.STAT5 || 0) + (s.Help || 0), 0.05),
      1200,
      2400,
    )
    transcribe('Cxcr5', a.t === 0 ? s.activation : 0.25 + 0.75 * (s.Survival || 0))
    transcribe('Ccr7', a.t === 1 ? s.activation : 1 - s.activation)
    for (let j = 0; j < rules.length; j++) {
      const gene = rules[j].complex
      if (gene === 'Ccr7' || gene === 'Cxcr5') {
        const basal = gene === 'Ccr7' ? (a.t === 0 ? 1 : 0) : a.t === 0 ? 0 : 0.25
        expression[j] = s.baseline[j] * (1 + 0.45 * (protein[gene] - basal))
      }
    }
    if (a.t === 0) {
      transcribe('CD40L', s.activation)
      transcribe('IL2', s.activation)
      transcribe('IFNG', (s.tonic || 0) + s.activation * (0.2 + 0.8 * (s.STAT5 || 0)))
      for (const gene of ['IL4', 'IL13', 'IL17A'])
        transcribe(gene, s.activation * (options.polarization?.[gene] ?? 0))
    } else transcribe('LT', 0.7 + 0.3 * (s.R5 || 0))
  }
  if (a.t === 1 || a.t === 2 || a.t === 5) {
    const uptake = (a.t === 1 ? s.BCR : s.Presentation) || 0
    transcribe('pMHC', uptake)
    transcribe('CD80', a.t === 5 ? 0 : uptake)
  }
  if (a.t === 5) {
    transcribe('Prox1', 1 + (s.Identity || 0), 600, 1000)
    transcribe('Lyve1', protein.Prox1, 900, 1200)
    const growth = (s.Growth || 0) * protein.Prox1
    s.birth = growth / 172800
    s.death = (0.14 + 0.9 * (1 - protein.Prox1)) / 172800
    s.density = clamp(
      s.density * Math.exp(dt * (s.birth - s.death - (s.density - 1) / 172800)),
      0.25,
      2,
    )
    s.diameter +=
      change(dt, 7200) *
      (clamp(1 + 0.25 * growth - 0.28 * (1 - protein.Prox1), 0.6, 1.45) - s.diameter)
    s.permeability +=
      change(dt, 2400) *
      (clamp(1 + 0.35 * growth - 0.23 * (1 - protein.Prox1), 0.4, 1.55) - s.permeability)
  }
  a.stick = 1 + 0.34 * (s.Adhesion || 0) + 0.1 * (s.FAK || 0)
  a.stiffness = 1 + 0.25 * (s.YAP || 0) - 0.18 * (a.fdc || 0)
  s.age += dt
}
