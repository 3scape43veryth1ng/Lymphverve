import { catalog, evidence } from './catalog.js'
export const types = ['T', 'B', 'DC', 'Mac', 'FRC', 'LEC', 'BEC', 'Pericyte']
const id = (s) => {
  if (
    typeof s !== 'string' ||
    !/^[A-Za-z0-9][A-Za-z0-9_.+ /:-]{0,99}$/.test(s) ||
    s in Object.prototype
  )
    throw Error('Invalid identifier: ' + String(s))
  return s
}
export function numeric(v, lo = 0, hi = 1e5) {
  if (!Number.isFinite(v) || v < lo || v > hi) throw Error('Out-of-range number: ' + v)
  return v
}
function coefficients(map, low = 0) {
  if (!map || typeof map !== 'object' || Array.isArray(map)) throw Error('Expected coefficient map')
  for (const [k, v] of Object.entries(map)) {
    id(k)
    numeric(v, low, 100)
  }
}
export class EvidenceContext {
  constructor(key, records) {
    const entry = Object.hasOwn(records, key) && records[key]
    if (
      !Array.isArray(entry) ||
      entry.length !== 3 ||
      typeof entry[0] !== 'string' ||
      typeof entry[2] !== 'string' ||
      !(entry[1] === null || typeof entry[1] === 'string')
    )
      throw Error('Missing evidence: ' + key)
    ;[this.tissue, this.doi, this.note] = entry
    this.source = key
  }
}
export class ReactionRule {
  constructor(row, records) {
    id(row.id)
    id(row.ligand)
    if (
      !Array.isArray(row.receptor) ||
      !row.receptor.length ||
      !Array.isArray(row.to) ||
      !row.to.length
    )
      throw Error('Missing receptor or target')
    row.receptor.forEach(id)
    row.to.forEach(id)
    numeric(row.kd, 1e-8)
    if (row.via) row.via.forEach(id)
    for (const k of Object.keys(row.effects))
      if (
        [
          'type',
          'protein',
          'drive',
          'rules',
          'expression',
          'rna',
          'names',
          'extra',
          'surface',
          'inputs',
          'strength',
          'total',
          'occ',
          'local',
          'age',
          'baseline',
          'r7',
          'r5',
          'activation',
          'density',
          'diameter',
          'birth',
          'death',
          'permeability',
        ].includes(k)
      )
        throw Error('Reserved pathway ' + k)
    coefficients(row.effects, -100)
    coefficients(row.expression ?? {})
    numeric(row.uptake ?? 0, 0, 1)
    numeric(row.taxis ?? 0, -5, 5)
    for (const k of ['bindSeconds', 'internalSeconds', 'recycleSeconds', 'responseSeconds'])
      if (row[k] != null) numeric(row[k], 0.01, 1e8)
    Object.assign(this, row)
    this.evidence = new EvidenceContext(row.source, records)
    this.complex = row.receptor.slice().sort().join('+')
  }
}
export class SignalRegistry {
  constructor(extra = {}, options = {}) {
    const records = { ...evidence, ...extra.evidence }
    for (const k of Object.keys(extra.evidence || {}))
      if (Object.hasOwn(evidence, k)) throw Error('Duplicate evidence ' + k)
    this.signals = new Map()
    this.rules = []
    this.excluded = []
    this.channels = []
    this.audit = []
    this.byType = Object.fromEntries(types.map((k) => [k, []]))
    const ids = new Set()
    for (const s of [...catalog.signals, ...(extra.signals ?? [])]) {
      id(s.id)
      if (this.signals.has(s.id)) throw Error('Duplicate signal ' + s.id)
      if (!['soluble', 'contact', 'force'].includes(s.mode))
        throw Error('Unknown transport ' + s.id)
      if (s.mode === 'soluble') {
        numeric(s.D, 0, 500)
        numeric(s.decay, 0, 10)
      }
      for (const k of ['gene', 'by', 'precursor']) if (s[k]) id(s[k])
      for (const k of ['conversion', 'inlet', 'exchange', 'plasma'])
        if (s[k] != null) numeric(s[k], 0, 1e3)
      if (s.matrix) {
        if (!Array.isArray(s.matrix) || s.matrix.length !== 3) throw Error('Bad matrix kinetics')
        s.matrix.forEach((v) => numeric(v))
      }
      coefficients(s.from)
      this.signals.set(s.id, { ...s })
    }
    const channels = new Map()
    for (const data of [...catalog.rules, ...(extra.rules ?? [])]) {
      const rule = new ReactionRule(data, records)
      if (ids.has(rule.id)) throw Error('Duplicate reaction ' + rule.id)
      ids.add(rule.id)
      const signal = this.signals.get(rule.ligand)
      if (!signal) throw Error('Unknown ligand ' + rule.ligand)
      const targets = rule.to.filter((t) => types.includes(t))
      const status = !targets.length
        ? 'outside-tissue'
        : (rule.explore || !catalog.rules.includes(data)) && options.evidence !== 'explore'
          ? 'exploration-only'
          : rule.stimulus && !options.antigen
            ? 'no-antigen'
            : 'included'
      this.audit.push({ id: rule.id, status, targets, context: rule.evidence })
      if (status !== 'included') {
        this.excluded.push(rule)
        continue
      }
      this.rules.push(rule)
      for (const t of targets) {
        // Two downstream effects of the same binding event share one occupancy and uptake.
        const name = [t, signal.id, rule.complex].join(':')
        let ch = channels.get(name)
        if (ch) {
          if (ch.kd !== rule.kd) throw Error('Conflicting affinity ' + name)
          for (const [k, v] of Object.entries(rule.effects))
            ch.effects[k] = (ch.effects[k] || 0) + v
          ch.ids.push(rule.id)
          continue
        }
        ch = {
          ...rule,
          ids: [rule.id],
          signal,
          target: t,
          effects: { ...rule.effects },
          gain: rule.expression?.[t] ?? 1,
        }
        channels.set(name, ch)
        this.byType[t].push(ch)
        this.channels.push(ch)
      }
    }
    this.contactsIndex = 0
    for (const m of this.signals.values())
      if (m.mode === 'contact' && this.channels.some((c) => c.signal === m))
        m.index = this.contactsIndex++
    const selected = new Set(this.channels.map((c) => c.signal.id))
    for (const name of selected) {
      const r = this.signals.get(name)
      if (!r) throw Error('Missing precursor ' + name)
      if (r.precursor) {
        const p = this.signals.get(r.precursor)
        if (!p || p.mode !== 'soluble' || !r.conversion || p === r) throw Error('Invalid precursor')
        selected.add(p.id)
      }
    }
    this.fields = [...this.signals.values()].filter(
      (s) => s.mode === 'soluble' && selected.has(s.id),
    )
    this.contacts = [...this.signals.values()].filter(
      (s) => s.mode === 'contact' && selected.has(s.id),
    )
    for (const channels of Object.values(this.byType)) {
      const complexes = new Map()
      for (const ch of channels) {
        if (!complexes.has(ch.complex)) complexes.set(ch.complex, complexes.size)
        ch.first = !channels.some(
          (other) => other !== ch && other.group === complexes.get(ch.complex),
        )
        ch.group = complexes.get(ch.complex)
        ch.outputs = Object.entries(ch.effects)
      }
    }
  }
}
