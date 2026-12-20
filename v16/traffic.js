// Hypothesis model for human paracortical access. No B, T or GC maps enter here.
import access from './access.json' with { type: 'json' }
import { random } from '../v14/model.js'
export { access }
export const stages = ['Tissue search', 'Sinus probe', 'Inside sinus']
export const lineages = ['B', 'T', 'NK']
const lineage = (g) => (g === 0 ? 0 : g === 6 ? 2 : 1)
function events() {
  return {
    presented: 0,
    rolled: 0,
    arrested: 0,
    eligibleMinutes: 0,
    accessMinutes: 0,
    probes: 0,
    withdrawn: 0,
    crossed: 0,
    returned: 0,
    drained: 0,
    initialOut: 0,
    firstHEV: 0,
    firstMinutes: 0,
    exitHEV: 0,
    dwellMinutes: 0,
  }
}
const vector = () => new Float64Array(access.hev.length)
export class Traffic {
  constructor(m, opts) {
    this.rng = random(m.seed ^ 0x61e39)
    this.events = lineages.map(events)
    this.receptor = opts.receptor ?? 1
    this.source = opts.lipid ?? 1
    this.density = opts.cortical ?? 1
    this.pnad = opts.pnad ?? 1
    this.legacyEntry = opts.legacyEntry ?? false
    this.sharedLEC = opts.sharedLEC ?? false
    this.resolution = opts.width ?? 260
    if (
      ![this.source, this.density, this.receptor, this.pnad].every(
        (x) => Number.isFinite(x) && x >= 0 && x <= 1,
      ) ||
      !(this.resolution > 0 && Number.isFinite(this.resolution))
    )
      throw Error('Invalid portal parameters')
    this.flow = vector()
    this.lumen = vector()
    this.tissue = vector()
    this.access = vector()
    this.contrast = vector()
    // Cortical availability alters competent endothelial area. The scaffold
    // and fluid paths are identical in this comparison, even with closed gates.
    m.domain = {
      ...m.domain,
      lines: [...m.domain.lines, ...access.lines],
      fluid: access.fluid,
      sinusDistance: access.collector.map((v, i) => Math.min(v, access.cortex[i])),
    }
    m.mesh.domain = m.domain
    m.mesh.fluid = access.fluid
    if (!this.legacyEntry)
      m.mesh.hev = Array.from(m.domain.hev, (x, i) => x * (0.5 + 0.5 * access.hev[i]))
    m.mesh.lymph = Array.from(m.domain.lymph)
    for (let k = 0; k < m.domain.edges.length; k++) {
      const [i, j] = m.domain.edges[k],
        f = access.fluid.forward[k] + access.fluid.back[k]
      this.flow[i] += f
      this.flow[j] += f
    }
    this.update(m)
  }
  update(m) {
    // Gaussian unresolved encounters at voxel resolution, distance in current
    // tissue microns. The rim and trabecular paths alone never open a gate.
    const q = m.mesh,
      speed = (m.rate * (q.perfusion ?? 1)) / (m.scale * m.scale)
    for (let i = 0; i < this.access.length; i++) {
      const a = (Math.max(0, access.cortex[i] - 26) * m.scale) / this.resolution
      const b = (Math.max(0, access.collector[i] - 50) * m.scale) / this.resolution
      const c =
        this.density *
        Math.exp(-a * a) *
        (0.55 + 0.45 * (this.sharedLEC ? access.shared[i] : access.para[i]))
      const d = Math.exp(-b * b) * (0.4 + 0.6 * (this.sharedLEC ? access.shared[i] : access.lec[i]))
      q.lymph[i] = this.access[i] = 1 - (1 - c) * (1 - d)
      // Dimensionless steady two-pool balance. LEC supply, interfacial
      // exchange, tissue destruction and luminal washout. No S1P measurement.
      const src = this.source * (0.5 + access.source[i])
      const sink = 0.45 + access.sink[i] + (m.physiology ? 0.65 * m.physiology.x.clearance[i] : 0),
        leak = 0.12
      const f = speed * this.flow[i]
      const lumen = (this.lumen[i] =
        src / (0.5 + (0.4 * f) / (0.002 + f) + (leak * sink) / (sink + leak)))
      const tissue = (this.tissue[i] = (lumen * leak) / (sink + leak))
      this.contrast[i] = lumen / (0.5 + lumen) - tissue / (0.5 + tissue)
    }
  }
  // Candidate exposure is Poisson. Binding and arrest thin it separately.
  admit(m, h, i) {
    const a = m.uniqueRows ? null : m.profile(h),
      e = this.events[lineage(m.g[h])]
    e.presented++
    if (this.legacyEntry) {
      e.arrested++
      return true
    }
    const roll = this.pnad * (0.67 + 0.33 * (a?.sell ?? 0.3)) * (0.8 + 0.2 * access.hev[i])
    if (this.rng() >= roll) return false
    e.rolled++
    const chem = m.fields[2][i]
    const arrest =
      (m.physiology ? 0.7 + 0.3 * m.physiology.x.adhesion[i] : 1) *
      (0.6 + 0.4 * access.arrest[i]) *
      (0.75 + 0.25 * (a?.integrin ?? 0.3)) *
      (0.7 + (0.3 * (a?.ccr7 ?? 0.3) * chem) / (chem + 0.25))
    if (this.rng() >= arrest) return false
    e.arrested++
    return true
  }
  // Crossing responds to the transendothelial S1P difference, not distance
  // to the node surface. Expression regularizes a basal competence because
  // zero reads cannot establish absence of protein.
  competence(m, h) {
    const a = m.profile(h)
    const recovery =
      m.path[h] === 0 || m.path[h] === 6 ? 1 : -Math.expm1(-(m.minute - m.birth[h]) / 90)
    return (
      this.receptor *
      recovery *
      (0.55 + 0.45 * (a?.egress ?? 0.2)) *
      (1 - 0.85 * (a?.cd69 ?? 0)) *
      (1 - 0.9 * m.signal[h])
    )
  }
  exchange(m) {
    const rng = this.rng,
      n = m.rows.length,
      phys = m.physiology
    for (let h = 0; h < n; h++) {
      if (!m.alive[h]) continue
      if (m.minute % 10 === 0) m.updateState(h)
      if (!m.open) continue
      const g = m.g[h]
      if (g === 8 && m.path[h] === 5) {
        // Finite residence for recruited DCs. The initial DC compartment is distinct.
        if (rng() < -Math.expm1(-1 / 2880)) m.remove(h, true)
        continue
      }
      if (g > 6 || g === 5) continue
      const i = m.spot[h],
        a = m.profile(h),
        e = this.events[lineage(g)]
      const stage = m.stage[h],
        state = phys ? (a?.state ?? m.data.states[m.type[h]]) : null
      if (stage === 0) {
        if (phys && state === 'GC' && g === 0 && !phys.select(m, h, i)) continue
        const support = (g === 0 ? m.fields[4][i] : m.il7[i]) * (0.5 + (a?.survival ?? 0.1))
        if (rng() < 0.000009 / (1 + 3 * support)) {
          m.remove(h, true)
          continue
        }
        if (m.partner[h] >= 0) continue
        e.eligibleMinutes++
        const gate = this.access[i]
        e.accessMinutes += gate
        if (gate > 0.1) m.visited[h]++
        // Contact opportunities per minute, with a finite search speed.
        const probe =
          ((phys ? phys.motility(m, i, state, h) : 1) *
            (0.03 * gate * m.speed[m.type[h]] * m.mesh.permissive[i])) /
          8
        if (rng() >= probe) continue
        if (!m.firstProbe[h] && m.path[h] !== 0 && m.path[h] !== 6) {
          e.firstHEV++
          e.firstMinutes += m.minute - m.birth[h]
        }
        if (!m.firstProbe[h]) m.firstProbe[h] = m.minute
        e.probes++
        m.stage[h] = 1
        m.mobility[h] = 0
      } else if (stage === 1) {
        const cross = 0.65 * this.contrast[i] * this.competence(m, h)
        const withdraw = 0.24
        const z = rng()
        if (z < cross) {
          m.stage[h] = 2
          e.crossed++
        } else if (z < cross + withdraw) {
          m.stage[h] = 0
          m.mobility[h] = 1
          e.withdrawn++
        }
      } else {
        const f = (this.flow[i] * m.rate * (m.mesh.perfusion ?? 1)) / (m.scale * m.scale)
        const capture = (m.outflow * 0.28 * f) / (0.0015 + f)
        const back = 0.055
        if (rng() >= -Math.expm1(-capture - back)) continue
        if (rng() < capture / (capture + back)) {
          if (phys && state === 'GC' && g === 0) phys.gcExit++
          if (m.path[h] && m.path[h] !== 6) {
            e.exitHEV++
            e.dwellMinutes += m.minute - m.birth[h]
          } else if (m.path[h] === 0) e.initialOut++
          e.drained++
          m.remove(h)
        } else {
          m.stage[h] = 0
          m.mobility[h] = 1
          e.returned++
        }
      }
    }
    if (m.open) m.recruit()
  }
}
