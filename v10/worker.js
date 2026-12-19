import { featuresFor } from './predict.js'
import { model } from './engine.js'
import { condition } from './spatial.js'
import { grid8 as g } from '../organ/anatomy.js'
import { install } from '../organ/worker.js'

const netSources = { CXCL13: ['FRC'], CCL19: ['FRC'], CCL21: ['FRC', 'LEC'], IL7: ['FRC'] }
let selected = 0,
  wall = 'cell'
function trace(sim) {
  const coupler = sim.coupling
  const a =
    sim.cells.find((c) => c.uid === selected) ??
    sim.cells.find((c) => c.t === 0 && c.z > 0 && c.x < 0) ??
    sim.cells[0]
  let target = a
  if (wall !== 'cell') {
    const group = { LEC: coupler.lec, BEC: coupler.bec, Pericyte: coupler.pv }[wall]
    const dist = (b) => (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
    target = group.reduce((p, b) => (dist(b) < dist(p) ? b : p))
  }
  const s = target.state
  return {
    uid: target.uid,
    type: s.type,
    voxel: target.i,
    selected: a.uid,
    clock: sim.time,
    distance: Math.hypot(a.x - target.x, a.y - target.y, a.z - target.z) * sim.scale,
    state: {
      ...s.protein,
      Organizer: target.historyLT,
      ERK_lag_s: target.lag?.erk,
      AKT_lag_s: target.lag?.akt,
      Activation: s.activation,
      Diameter: s.diameter,
      Density: s.density,
      Permeability: s.permeability,
    },
    rna: s.rna,
    reactions: s.rules.map((r, i) => ({
      ids: r.ids,
      ligand: r.ligand,
      receptor: r.complex,
      mode: r.signal.mode,
      sources: r.field && netSources[r.ligand] ? netSources[r.ligand] : Object.keys(r.signal.from),
      input: s.inputs[i],
      available: s.surface[r.group],
      occupied: s.occ[i],
      capacity: s.expression[i],
      response: s.strength[i],
      effects: r.effects,
      localSource: r.field?.q[target.i] ?? null,
    })),
    learned: s.learned,
    features: featuresFor(target, coupler.f),
  }
}
function extras(sim) {
  const net = sim.coupling
  const diameters = g.lines.map((l) =>
    l.kind === 'sinus'
      ? l.p.reduce(
          (x, p) => x + (net.adj.get(g.at(...p))?.find((b) => b.t === 5)?.state.diameter ?? 1),
          0,
        ) / l.p.length
      : 1,
  )
  return {
    extraFields: net.f.extra.map((m) => m.c),
    fieldNames: net.f.mobile.map((m) => m.id),
    diameters,
    lec: net.lec.map((a) => [
      a.i,
      a.state.protein.Prox1,
      a.state.density,
      a.state.diameter,
      a.state.permeability,
    ]),
    trace: trace(sim),
    audit: net.registry.audit,
    label: net.conditioning?.label ?? (sim.cfg.anatomicalStart ? 'Anatomical start' : 'Emergence'),
  }
}
install({
  create(d) {
    selected = 0
    wall = 'cell'
    return model(
      d.cfg,
      d.parameters,
      d.ref,
      d.extension,
      d.cfg.mode === 'twin' ? condition(d.spatial) : null,
      d.forecast,
    )
  },
  extras,
  select(sim, d) {
    selected = d.uid
    wall = d.wall
    return trace(sim)
  },
})
