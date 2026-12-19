import { simulation, geometry, frame } from '../boundary/replay.js'
import { defaults } from './integrate.js'
import { Assay, components, cuts } from '../boundary/assay.js'
import { Boundary, conditions } from '../boundary/model.js'

// Change the threshold for the read-only assay only. No effect on cell motion.
export function adjustedComponents(points, cut, bShare) {
  const odds = (v) => v / (1 - v)
  const ratio = (odds(cut) * odds(bShare)) / odds(defaults.bShare)
  const adjustedCut = bShare === defaults.bShare ? cut : bShare >= 1 ? 1 : ratio / (1 + ratio)
  const a = components(points, adjustedCut)
  return {
    adjustedCut,
    adjustedGiant: a.giant,
    adjustedShare: a.share,
    adjustedArea: a.total,
    adjustedCount: a.large.length,
  }
}
export function validateParameters(p) {
  if (!p || typeof p !== 'object') throw Error('통합 설정 오류')
  const valid = (x) => Number.isFinite(x) && x >= 0 && x <= 1
  const out = {}
  for (const k of ['bShare', 'w19'])
    if (p[k] != null) {
      if (!valid(p[k])) throw Error('범위를 벗어난 모형 입력')
      out[k] = p[k]
    }
  if (p.ligands) {
    out.ligands = {}
    for (const key of ['Cxcl13', 'Ccl19', 'Ccl21a']) {
      const a = p.ligands[key]
      if (!Array.isArray(a) || a.length !== 4 || !a.every(valid)) throw Error('기질세포 입력 오류')
      out.ligands[key] = a.slice()
    }
  }
  return out
}
export function model(arm, seed, parameters) {
  if (!parameters) return simulation(arm, seed)
  if (!['strong', 'local', 'larger'].includes(arm)) throw Error('지원하지 않는 모형')
  const p = validateParameters(parameters)
  return new Boundary({ seed, ...conditions[arm][1], bShare: p.bShare, reference: p })
}
export function live(arm, seed, end, emit, parameters) {
  if (!Number.isInteger(end) || end < 0 || end > 1200 || end % 10) throw Error('실행 시간 오류')
  const s = model(arm, seed, parameters),
    an = new Assay(s)
  emit({ geometry: { ...geometry(s, an), dcs: s.dcs.map((c) => c.pos) }, arm, seed })
  for (;;) {
    const f = frame(s, an)
    if (parameters?.bShare > 0 && parameters.bShare < 1)
      f.adjusted = cuts.map((cut) => adjustedComponents(an.points, cut, parameters.bShare))
    for (const [i, n] of s.frc.entries())
      f.nodes[i].push(...[n.high, n.low, n.mrc].map((x) => Math.round(1e4 * x)))
    emit({ frame: f })
    if (s.time >= end) break
    for (let i = 0; i < 10; i++) s.step()
  }
  emit({ done: true })
}
