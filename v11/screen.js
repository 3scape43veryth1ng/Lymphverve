import protocol from './protocol.json' with { type: 'json' }

// Analysis only. Neither the boundary model nor the mechanics import this module.
export function checkLedger(r, start) {
  if (r.N !== start.N + r.entered - r.exited || r.N !== r.T + r.B + r.FRC + r.DC + r.Mac)
    throw Error('Total cell budget mismatch')
  if (r.offered === undefined) return
  for (const t of ['T', 'B'])
    if (r[t] !== start[t] + r['entered' + t] - r['exited' + t])
      throw Error('Lineage budget mismatch')
  if (
    r.entered !== r.enteredT + r.enteredB ||
    r.exited !== r.exitedT + r.exitedB ||
    r.exited > r.sinusProbes ||
    r.offered < r.arrested ||
    r.arrested !== r.entered + r.waiting + r.overflow + r.expired + r.returned
  )
    throw Error('Boundary budget mismatch')
}

// Cumulative cell-seconds allow separate estimates of sinus access and capture per exposure.
export function intervalBudget(start, end, lineage) {
  const change = (key) => end[key + lineage] - start[key + lineage]
  const admitted = change('entered')
  const captured = change('exited')
  const exposure = change('exposure')
  const total = change('person')
  if (
    !(end.time_s > start.time_s && total >= exposure && exposure >= 0) ||
    !(admitted >= 0 && captured >= 0) ||
    (captured && !exposure) ||
    admitted - captured !== end[lineage] - start[lineage]
  )
    throw Error('Invalid interval budget')
  return {
    startHour: start.time_s / 3600,
    endHour: end.time_s / 3600,
    lineage,
    admitted,
    captured,
    net: admitted - captured,
    sinusFraction: total ? exposure / total : null,
    exitsPerSinusHour: exposure ? (3600 * captured) / exposure : null,
  }
}

export function screen(records) {
  const start = records[0],
    last = records.at(-1)
  if (
    last?.time_s !== protocol.seconds ||
    records.length !== 1 + protocol.seconds / protocol.interval
  )
    throw Error('Incomplete six-hour run')
  for (const [j, r] of records.entries()) {
    if (
      r.time_s !== j * protocol.interval ||
      !Object.values(r).every(Number.isFinite) ||
      r.fluxError > 1e-6 ||
      r.volume <= 0
    )
      throw Error('Observation failed')
    checkLedger(r, start)
  }
  const metrics = {}
  let bounded = true
  for (const [key, limit] of Object.entries(protocol.absoluteRelativeTolerance)) {
    const change = Math.max(...records.map((r) => Math.abs(r[key] / start[key] - 1)))
    metrics['worst_' + key] = change
    bounded &&= change <= limit
  }
  const before = records.find((r) => r.time_s === last.time_s - 3600 * protocol.driftHours)
  const drift = (last.N - before.N) / start.N / protocol.driftHours
  const balance = bounded && Math.abs(drift) <= protocol.maxAbsoluteNetPerHourOverInitial
  const pair = last[protocol.primary] >= protocol.minEndingMinutes
  return {
    ...metrics,
    drift,
    bounded: +bounded,
    balance: +balance,
    pair: +pair,
    joint: +(balance && pair),
  }
}
