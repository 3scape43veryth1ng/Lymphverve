// Dimensionless hypotheses, deliberately separate from measured counts.
// Intracellular transcript detection can modulate a source already supported
// by a live stromal agent. No location mask is consulted after initialization.
const programs = {
  FDC: ['fdc', ['CXCL13', 'CR1', 'CR2', 'FDCSP', 'MFGE8']],
  MRC: ['mrc', ['TNFSF11', 'MADCAM1', 'ENPP2']],
  TRC: ['trc', ['CCL19', 'CCL21', 'IL7', 'PDPN']],
  CRC: ['crc', ['CXCL12', 'CXCL14', 'DCN']],
  PRC: ['pv', ['PI16', 'CD34', 'COL15A1', 'PDGFRA']],
  FRC: ['matrix', ['PDPN', 'COL1A1', 'COL3A1', 'LUM', 'DCN']],
  Tfr: ['reg', ['CTLA4', 'FOXP3', 'TIGIT', 'IL2RA']],
}
export function markerInput(state, score) {
  const entry = Object.hasOwn(programs, state) ? programs[state] : null
  const detected = (genes) => {
    const a = genes.map(score).filter((v) => v !== null)
    return a.length ? a.reduce((s, v) => s + v, 0) / a.length : null
  }
  return {
    source: entry?.[0],
    strength: entry ? detected(entry[1]) : null,
    confinement: state === 'GC' || state === 'Tfh' ? score('S1PR2') : null,
  }
}
export function stromalPrior(fields, state) {
  if (!Object.hasOwn(programs, state) || state === 'Tfr' || state === 'FDC') return null
  const name = programs[state][0]
  if (name !== 'matrix') return fields[name]
  return fields.trc.map((v, i) => (v + fields.mrc[i] + fields.crc[i] + fields.pv[i]) / 4)
}
export class SignalInputs {
  constructor(n) {
    this.signals = Object.fromEntries(
      Object.values(programs).map(([k]) => [k, new Float64Array(n)]),
    )
  }
  reset() {
    for (const a of Object.values(this.signals)) a.fill(0)
  }
  accumulate(i, a) {
    if (a?.source && a.strength > 0) this.signals[a.source][i] += a.strength
  }
  fraction(key, i) {
    const u = this.signals[key][i]
    return u / (1 + u)
  }
  goal(key, i, goal) {
    if (key === 'help') return goal / (1 + this.fraction('reg', i))
    if (!['trc', 'fdc', 'mrc', 'crc', 'pv'].includes(key)) return goal
    const signal = this.fraction(key, i)
    const support = key === 'fdc' ? 0 : this.fraction('matrix', i)
    return goal + (1 - goal) * (0.25 * signal + 0.05 * support)
  }
}
