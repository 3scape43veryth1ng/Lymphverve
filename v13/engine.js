import { Portals } from './portals.js'
import { Maintenance, check, config } from '../v12/engine.js'
import { walk } from '../v12/cells.js'
import { observer } from '../v12/observer.js'
import { System } from './system.js'
import { Biology, panel } from './biology.js'
import { Solutes } from './transport.js'
import { Branches } from './branches.js'
import { credit } from '../v10/credit.js'
export const settings = {
  nodes: 8,
  spleen: 1,
  stepSeconds: 60,
  advection: 1,
  diffusion: 1,
  mobility: 1,
  help: 1,
  epitope: 1,
  repertoire: 32,
  branches: 1,
}
export function configure(input) {
  const { pattern = 'section', ...rest } = input
  const keys = [...Object.keys(settings), 'portals', 'early']
  const base = config({
    ...Object.fromEntries(Object.entries(rest).filter(([k]) => !keys.includes(k))),
    pattern: pattern === 'mixed' ? 'mixed' : 'anatomical',
  })
  const opt = { ...settings, ...base, ...input, pattern }
  if ('early' in opt && ![0, 1].includes(opt.early)) throw Error('Invalid source switch')
  if ('portals' in opt && ![0, 1].includes(opt.portals)) throw Error('Invalid portal switch')
  if (!['anatomical', 'mixed', 'section', 'experienced'].includes(pattern))
    throw Error('Invalid initial tissue')
  for (const k of Object.keys(settings))
    if (!Number.isFinite(opt[k]) || opt[k] < 0) throw Error('Invalid ' + k)
  if (
    ![60, 30, 15].includes(opt.stepSeconds) ||
    !Number.isSafeInteger(opt.nodes) ||
    opt.nodes < 1 ||
    opt.nodes > 32 ||
    !Number.isSafeInteger(opt.repertoire) ||
    opt.repertoire < 2 ||
    opt.repertoire > 1e6 ||
    !Number.isSafeInteger(opt.epitope) ||
    opt.epitope >= opt.repertoire ||
    ['mobility', 'help', 'advection', 'branches', 'spleen'].some((k) => opt[k] > 1) ||
    opt.diffusion > 4
  )
    throw Error('Invalid multiscale range')
  return { base, opt }
}
export class Hybrid extends Maintenance {
  constructor(input = {}, library = null) {
    const { base, opt } = configure(input)
    super(base)
    this.bio = new Biology(this, opt, library)
    this.system = new System(this, opt)
    if (opt.portals) this.portals = new Portals(this, true)
    this.sprouts = new Branches(this, opt)
    this.env.fields(this, 0)
    this.solute = new Solutes(this, opt, this.bio.lib)
    this.solute.captureLocal(this)
    this.solute.connect(this)
    this.bio.prepare(this)
    // Scale production for the represented systemic tissue, never with the measured count error.
    const scale = 1 + (opt.nodes - 1) * 0.7 + opt.spleen * 0.4
    this.cfg.marrow *= scale
    this.cfg.thymus *= scale
    // Include the upstream pipeline for the extra organs at time zero.
    this.system.seedMaturation(this)
  }
  step() {
    this.minute++
    this.sprouts.step(this)
    this.env.step(this)
    this.solute.step(this)
    walk(this)
    if (this.minute % 5 === 0) this.bio.prepare(this)
    this.circuit.step(this)
  }
  census() {
    const c = super.census()
    this.system.census(c)
    const a = this.occ.filter(Boolean)
    for (const [k, f] of [
      ['Tfh', 'Tfh'],
      ['GCB', 'GC B'],
      ['plasma', 'Plasma'],
    ])
      c[k] = a.filter((b) => b.fate === f).length
    const all = a.filter((b) => b.t === 1 && b.fate === 'GC B')
    c.meanGcAffinity = all.reduce((v, x) => v + x.affinity, 0) / Math.max(1, all.length)
    c.border = this.bio.border
    c.ifz = this.bio.ifz
    c.tipSegments = this.sprouts.edges.length
    c.grown = this.sprouts.born
    c.pruned = this.sprouts.pruned
    c.soluteResidual = this.solute.maxResidual
    for (const [i, k] of this.solute.names.entries()) {
      let z = 0
      for (const p of this.slots) z += this.solute.c[i][p.i]
      c['mean_' + k] = z / this.slots.length
    }
    for (const t of [0, 1]) {
      const name = t ? 'B' : 'T'
      const sums = panel.map(() => 0)
      for (const a of this.occ)
        if (a?.t === t) {
          const values = this.bio.scores(a)
          for (let j = 0; j < sums.length; j++) sums[j] += values[j]
        }
      panel.forEach((k, j) => (c[name + '_' + k] = sums[j] / Math.max(1, c[name])))
    }
    return { ...c, ...this.bio.events }
  }
  snapshot() {
    const frame = super.snapshot()
    frame.details = []
    for (const row of frame.rows) {
      const a = this.occ[row[2]],
        p = this.slots[row[2]]
      row.splice(8, 8, ...this.bio.scores(a).map((x) => +x.toFixed(4)))
      frame.details.push(
        this.bio.describe(a, p).map((x) => (typeof x === 'number' ? +x.toFixed(4) : x)),
      )
    }
    frame.sprouts = structuredClone(this.sprouts.edges)
    frame.wall = this.slots.map((p) => +p.wall.toFixed(3))
    return frame
  }
}
export function run(input, notify = () => {}, saveEvery = 360, library = null) {
  const cfg = configure(input).opt
  const m = new Hybrid(cfg, library),
    measure = observer(m)
  const result = {
    version: 13,
    credit,
    cfg,
    geometry: m.geometry(),
    markers: panel,
    rows: [],
    snapshots: [],
  }
  result.geometry.staticProfiles = m.static.filter((a) => a.t < 4).map((a) => a.profile)
  result.reference = m.bio.lib.info
  for (;;) {
    const row = { ...m.census(), ...measure(m, true) }
    check(row, result.rows[0] ?? row)
    result.rows.push(row)
    const frame = !(m.minute % saveEvery) || m.minute === cfg.hours * 60 ? m.snapshot() : null
    if (frame) result.snapshots.push(frame)
    if (m.minute % 60 === 0) notify(row, frame, result)
    if (m.minute >= cfg.hours * 60) break
    for (let j = 0; j < 10; j++) m.step()
  }
  result.tracking = m.system.finish(m)
  return result
}
