import protocol from './protocol.json' with { type: 'json' }
const max = (rows, metric) => Math.max(...rows.map(metric))
const mean = (rows, metric) => rows.reduce((n, r) => n + metric(r), 0) / rows.length
const share = (r) => r.B / (r.T + r.B)
export function screen(rows) {
  const limits = protocol.screen
  const first = rows[0],
    end = rows.at(-1)
  if (first.minute !== 0 || rows.some((r, i) => r.minute !== i * protocol.observationMinutes))
    throw Error('Missing ten-minute sample')
  if (end.minute < limits.lastHours * 60) return null
  const recent = rows.slice(-limits.lastHours * 6)
  const worst = (k) => max(recent, (r) => Math.abs(r[k] / first[k] - 1))
  const changes = Object.fromEntries(['N', 'T', 'B', 'volume'].map((k) => ['max_' + k, worst(k)]))
  const shareDiff = max(recent, (r) => Math.abs(share(r) - share(first)))
  const dayChange =
    (mean(recent.slice(-144), (r) => r.N) - mean(recent.slice(-288, -144), (r) => r.N)) / first.N
  const stable =
    changes.max_N <= limits.countLimit &&
    changes.max_volume <= limits.volumeLimit &&
    changes.max_T <= limits.lineageLimit &&
    changes.max_B <= limits.lineageLimit &&
    shareDiff <= limits.shareLimit &&
    Math.abs(dayChange) <= limits.dayMeanChange
  const persistent = end.tissue70_minutes >= limits.terminalPairHours * 60
  return {
    ...changes,
    shareDiff,
    dayChange,
    stable: +stable,
    persistent: +persistent,
    joint: +(stable && persistent),
    unbroken: +(end.tissue70_minutes === end.minute),
    last48WithTwo: mean(recent, (r) => Number(r.tissue70_candidates >= 2)),
  }
}
export function compact(rows) {
  const end = rows.at(-1),
    first = rows[0]
  const summary = {
    ...screen(rows),
    hours: end.minute / 60,
    N: end.N,
    T: end.T,
    B: end.B,
    volume: end.volume,
    lymph: end.lymph,
    initialPair: first.tissue70_candidates,
    terminalPair: end.tissue70_candidates,
  }
  for (const key of ['tissue65', 'tissue70', 'tissue75', 'all70'])
    summary[key + '_hours'] = end[key + '_minutes'] / 60
  for (const k of [
    'volume',
    'lymph',
    'N',
    'activeT',
    'activeB',
    'effectorT',
    'effectorB',
    'T_Cd69',
    'B_Cd69',
    'maxCloneT',
    'maxCloneB',
  ])
    summary['peak_' + k] = max(rows, (r) => r[k])
  for (const t of ['T', 'B']) {
    for (const k of [
      'admit',
      'returned',
      'newAdmit',
      'exits',
      'deaths',
      'divisions',
      'mature',
      'blood',
      'total',
      'produced',
      'diverted',
      'expired',
    ])
      summary[k + t] = end[k + t]
    summary['access' + t] = end['sinusMin' + t] / end['cellMin' + t]
    summary['turnoverHours' + t] = end['exits' + t]
      ? end['cellMin' + t] / (60 * end['exits' + t])
      : null
  }
  return summary
}
