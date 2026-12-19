// A snapshot estimates a conditional expression profile. Temporal inference requires
// a model fit to paired measurements and labeled with a positive time interval.
export function predict(model, trace) {
  if (!model || !model.types.includes(trace.type)) return []
  const x = model.features.map((name, i) => {
    const v = name.startsWith('type.') ? Number(name.slice(5) === trace.type) : trace.features[name]
    if (!Number.isFinite(v) || !Number.isFinite(model.center[i]))
      throw Error('Missing feature ' + name)
    return v - model.center[i]
  })
  return model.rows.map((row) => {
    let v = row[1]
    for (let i = 0; i < x.length; i++) v += x[i] * row[i + 3]
    if (!Number.isFinite(v) || !Number.isFinite(row[2])) throw Error('Invalid coefficients')
    return { gene: row[0], estimate: Math.max(0, v), rmse: row[2] }
  })
}

// Paired models are opt-in only. A stored forecast may change receptor and
// secretion capacity at its labeled horizon, never in the interval that generated it.
export function featuresFor(a, fluid) {
  return {
    ERK: a.erk,
    AKT: a.akt,
    NFkB: a.nfk,
    proximal: a.src,
    CCR7: a.r7,
    CXCR5: a.r5,
    STAT1: a.state.STAT1 ?? 0,
    contacts: a.n ?? 0,
    flow: fluid.hyd.speed[a.i],
    speed: a.speed * 60,
    ...Object.fromEntries(fluid.mobile.map((m) => ['field.' + m.id, m.c[a.i]])),
  }
}
export function scheduled(model, registry, period) {
  if (
    model?.mode !== 'paired' ||
    !Number.isInteger(model.seconds) ||
    model.seconds <= 0 ||
    model.seconds % period
  )
    throw Error('Paired model horizon must be a positive multiple of the signal interval')
  const genes = new Set([
    ...registry.fields.map((m) => (m.gene || m.id).toUpperCase()),
    ...registry.channels.flatMap((r) => r.receptor.map((g) => g.toUpperCase())),
  ])
  const rows = model.rows.filter((r) => genes.has(r[0].toUpperCase()))
  if (!rows.length) throw Error('No regulated ligand or receptor genes in paired model')
  if (!model.types.every((t) => ['T', 'B', 'DC', 'Mac', 'FRC'].includes(t)))
    throw Error('Unsupported forecast type')
  const subset = { ...model, rows }
  return (a, f, time) => {
    const s = a.state
    if (!model.types.includes(s.type) || time % model.seconds !== 0) return
    const next = predict(subset, { type: s.type, features: featuresFor(a, f) })
    // Recenter within a type. Bounded, uncertainty-weighted deviations are a sensitivity model.
    if (!s.firstPrediction) s.firstPrediction = next
    if (s.pending) {
      s.learned = s.pending
      for (let j = 0; j < s.rules.length; j++) {
        const r = s.rules[j]
        const v = Math.min(...r.receptor.map((g) => s.learned[g.toUpperCase()] ?? 1))
        const base = s.originalExpression[j]
        s.expression[j] = (s.expression[j] * v) / (s.lastScale[j] || 1)
        s.baseline[j] = base * v
        s.lastScale[j] = v
      }
    } else {
      s.originalExpression = s.baseline.slice()
      s.lastScale = new Float64Array(s.baseline.length).fill(1)
    }
    s.pending = Object.fromEntries(
      next.map((r, i) => [
        r.gene.toUpperCase(),
        Math.exp(
          Math.max(
            -0.35,
            Math.min(0.35, ((r.estimate - s.firstPrediction[i].estimate) * 0.25) / (1 + r.rmse)),
          ),
        ),
      ]),
    )
  }
}
