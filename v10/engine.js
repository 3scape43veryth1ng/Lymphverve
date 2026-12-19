import { banks, prepattern } from '../v12/initial.js'
import { Recirculation } from '../v11/traffic.js'
import { scheduled } from './predict.js'
import { organizer } from './lineage.js'
import { passage } from './kinetics.js'
import { Organ } from '../organ/engine.js'
import { grid8 as g, clamp } from '../organ/anatomy.js'
import { initial } from '../organ/seed.js'
import { matched } from '../study/matched.js'
import { Random } from '../mouse/simulation.js'
import { CoupledFluid } from './transport.js'
import { SignalRegistry, numeric, types } from './registry.js'
import { makeState, sense } from './program.js'
import prior from './priors.json' with { type: 'json' }

const mean = (a, fn) => a.reduce((x, v) => x + fn(v), 0) / Math.max(1, a.length)
export function settings(input = {}) {
  const opt = {
    mode: 'emergence',
    evidence: 'baseline',
    antigen: 0,
    pulseSeconds: 1800,
    period: 20,
    tonic: 0.08,
    ...input,
  }
  if (!['emergence', 'twin'].includes(opt.mode) || !['baseline', 'explore'].includes(opt.evidence))
    throw Error('Unknown experiment mode')
  if (![2, 10, 20].includes(opt.period)) throw Error('Choose signaling interval 2/10/20 seconds')
  for (const k of ['antigen', 'tonic']) numeric(opt[k], 0, 10)
  if (opt.mobility || opt.historyLT) {
    if (opt.evidence !== 'explore')
      throw Error('Organizer history and diffusion delays require exploratory mode.')
    for (const v of Object.values(opt.mobility ?? {})) numeric(v, 0.001, 1000)
  }
  if (opt.antigen && opt.evidence !== 'explore')
    throw Error('Antigen input requires exploratory mode.')
  numeric(opt.pulseSeconds, 1, 86400)
  for (const map of [opt.sensitivity, opt.release, opt.polarization])
    for (const x of Object.values(map || {})) numeric(x, 0, 10)
  for (const x of Object.values(opt.block ?? {})) numeric(x, 0, 1)
  return opt
}
const patch = (i, t) => ({
  i,
  t,
  uid: -(i * 10 + t),
  x: g.pos[i][0],
  y: g.pos[i][1],
  z: g.pos[i][2],
  fx: 0,
  fy: 0,
  fz: 0,
})
const value = (a, gene) =>
  gene === 'stress'
    ? Math.min(1, Math.hypot(a.fx, a.fy, a.fz))
    : gene === 'mrc'
      ? a.mrc
      : (a.state.protein[gene] ?? 0)
function incoming(a, b) {
  for (const s of b.emit)
    a.state.local[s.index] += s.from[b.state.type] * (s.by ? value(b, s.by) : 1)
}

export class Coupling {
  constructor(options, extension = {}, ref = {}, conditioning = null, forecast = null) {
    this.options = options
    this.registry = new SignalRegistry(extension, options)
    this.ref = Object.fromEntries(types.map((t) => [t, { ...prior.ref[t], ...ref[t] }]))
    if (forecast) {
      if (options.evidence !== 'explore')
        throw Error('Paired RNA feedback requires exploration mode')
      this.forecast = scheduled(forecast, this.registry, options.period)
    }
    this.conditioning = conditioning
    this.sourceLists = {}
    this.contactLists = {}

    for (const t of types) {
      this.contactLists[t] = this.registry.contacts.filter((v) => v.from[t] > 0)
    }
  }
  setup(a) {
    const s = makeState(a, this.registry, this.ref, this.options)
    a.emit = this.contactLists[s.type]
    // Healthy scRNA detection fraction is a heterogeneous prior, not evidence of protein secretion.
    if (
      a.t === 0 &&
      new Random(Math.imul(a.uid, 0x792891) ^ 0x414204).next() < prior.T_Ifng_detected
    ) {
      s.tonic = this.options.tonic
      s.protein.IFNG = s.rna.IFNG = s.tonic
    }
    if (this.options.mobility && a.rad) {
      const lag = (g) => passage(this.options.mobility, g, a.rad)
      a.lag = { erk: lag('Mapk1'), akt: lag('Akt1'), src: lag(a.t === 0 ? 'Lck' : 'Syk') }
    }
    s.r7 = s.rules.findIndex((r) => r.complex === 'Ccr7')
    s.r5 = s.rules.findIndex((r) => r.complex === 'Cxcr5')
    if (a.t === 0) s.rna.Ccr7 = s.protein.Ccr7 = 1
    if (a.t === 1) s.rna.Cxcr5 = s.protein.Cxcr5 = 0.25
  }
  initialize(sim) {
    if (sim.cfg.homeostasis) this.home = new Recirculation(sim)
    const f = (this.f = new CoupledFluid(sim.cfg, this.registry))
    this.lec = [...new Set([...g.scs, ...g.med])].map((i) => patch(i, 5))
    this.bec = g.peri.map((i) => patch(i, 6))
    this.pv = g.peri.filter((i) => g.blood[i] < 0.85).map((i) => patch(i, 7))
    this.walls = [...this.lec, ...this.bec, ...this.pv]
    this.adj = new Map()
    for (const a of this.walls) {
      if (!this.adj.has(a.i)) this.adj.set(a.i, [])
      this.adj.get(a.i).push(a)
    }
    for (const a of [...sim.cells, ...this.walls]) this.setup(a)
    for (const t of types) {
      this.sourceLists[t] = f.extra
        .filter((m) => m.from[t] > 0)
        .map((m) => {
          const gene = (m.gene || m.id).toUpperCase()
          const x = this.ref[t][gene],
            max = Math.max(0, ...types.map((u) => this.ref[u][gene] ?? 0))
          const priorFactor = x > 0 && max > 0 ? 0.7 + 0.3 * Math.sqrt(x / max) : 1
          return {
            m,
            gene: m.gene || m.id[0] + m.id.slice(1).toLowerCase(),
            rate: m.from[t] * priorFactor * (this.options.release?.[m.id] ?? 1),
          }
        })
    }
    for (const m of f.extra)
      m.active = !!(Object.keys(m.from).length || m.exchange || m.inlet || m.precursor)
    if (this.options.historyLT) sim.initial.organizer = organizer(sim.nodes, sim.edges, sim.scale)
    this.conditioning?.init(this, sim)
    return f
  }
  resetContacts(cells) {
    for (const wall of this.walls) wall.state.local.fill(0)
    for (const a of cells) {
      if (!a.state) this.setup(a)
      a.state.local.fill(0)
      const near = this.adj.get(a.i)
      // Local wall interactions are voxel-scale contact proxies.
      if (near)
        for (const b of near) {
          incoming(a, b)
          incoming(b, a)
        }
    }
  }
  contact(a, b) {
    if (b.emit.length) incoming(a, b)
    if (a.emit.length) incoming(b, a)
  }
  deposit(a, vol) {
    const s = a.state,
      t = s.type,
      i = a.i
    for (const { m, rate, gene } of this.sourceLists[t]) {
      const induction = m.by ? value(a, m.by) : 1
      const mult = (m.by ? 1 : 1 + (s.protein[gene] || 0)) * (s.learned?.[gene.toUpperCase()] ?? 1)
      m.q[i] += (rate * induction * mult) / vol
    }
    for (let k = 0; k < s.rules.length; k++) {
      const ch = s.rules[k],
        m = ch.field
      if (!m) continue
      const uptake = ch.uptake ?? 0.00016
      m.uptake[i] += (uptake * s.expression[k] * s.surface[ch.group]) / (1 + m.c[i] / ch.kd)
    }
  }
  release(sim) {
    const f = this.f
    // Initialization relaxes endogenous solutes before time zero.
    f.clock = sim.history ? sim.time : Infinity
    for (const m of f.extra) m.q.fill(0)
    for (const m of f.mobile) m.uptake.fill(0)
    for (const a of sim.cells) this.deposit(a, sim.vol)
    for (const a of this.walls) this.deposit(a, sim.vol)
    if (
      this.forecast ||
      this.registry.fields
        .slice(0, 4)
        .some((m) => this.registry.channels.some((ch) => Object.hasOwn(ch.effects, m.gene)))
    ) {
      for (const a of sim.nodes) {
        const s = a.state
        const change = (k, x) => {
          const gene = f.mobile[k].gene
          const ratio = (s.learned?.[gene.toUpperCase()] ?? 1) * (1 + (s.protein[gene] ?? 0))
          f.sources[k][a.i] += ((ratio - 1) * x) / sim.vol
        }
        change(0, 0.33 * a.cx)
        change(1, 0.38 * sim.prior.w19 * a.c19)
        change(2, 0.36 * (1 - sim.prior.w19) * a.c21)
        change(3, 0.044 * (a.low + a.high + 0.14 * a.mrc))
      }
    }
    for (const a of this.lec) {
      f.sources[2][a.i] += (0.0016 * a.state.protein.Prox1 * a.state.density) / sim.vol
    }
    for (const m of f.mobile.slice(0, 4)) {
      const factor = this.options.release?.[m.id] ?? 1
      if (factor !== 1) for (const i of g.active) m.q[i] *= factor
    }
    this.conditioning?.release(this, sim)
  }
  stromal(a, sim) {
    // Add receptor feedback to the network-wide FRC contact estimate.
    const s = a.state
    a.lt = sim.relax(a.lt, sim.cfg.feedback * (s.StromalLT || 0), 1900)
    a.tnf = sim.relax(a.tnf, sim.cfg.feedback * (s.StromalTNF || 0), 2100)
    a.yap = sim.relax(a.yap, s.YAP || 0, 840)
  }
  respond(sim) {
    const dt = this.options.period
    if ((sim.time + sim.dt) % dt) return
    for (const a of sim.cells) {
      sense(a, dt, this.options)
      this.forecast?.(a, this.f, sim.time + sim.dt)
    }
    let barrier = 0
    for (const a of this.walls) {
      sense(a, dt, this.options)
      const s = a.state
      if (a.t === 5) this.f.lymph[a.i] = s.density * s.diameter ** 2 * s.permeability
      if (a.t === 6) barrier += s.Barrier || 0
    }
    this.f.exchangeFactor = 1 - (0.2 * barrier) / this.bec.length
  }
  receptors(a, sim) {
    const s = a.state
    a.r5 = s.R5 ?? 0
    a.r7 = s.R7 ?? 0
    a.available = s.r7 < 0 ? 0 : s.surface[s.rules[s.r7].group]
  }
  gradient(a, d, f) {
    const s = a.state
    if (s.r5 < 0 || s.r7 < 0) return s.extra[d]
    const x = s.expression[s.r5] * s.surface[s.rules[s.r5].group]
    return (
      f.gradient[d][a.i] * x +
      f.gradient[d + 3][a.i] * s.expression[s.r7] * a.available +
      s.extra[d]
    )
  }
  effector(a, sim) {
    const s = a.state
    a.erk = clamp(a.erk + 0.003 * sim.dt * ((s.ERK || 0) + (s.Lck || 0) + (s.Syk || 0)))
    a.akt = clamp(a.akt + 0.002 * sim.dt * ((s.AKT || 0) + (s.Survival || 0)))
    a.nfk = clamp(a.nfk + 0.003 * sim.dt * (s.NFkB || 0))
  }
  egress(a) {
    return (0.7 + 0.6 * (a.state.Egress || 0)) * this.f.lymph[a.i]
  }
  metrics() {
    const avg = (k) => mean(this.lec, (a) => a.state[k] || 0)
    return {
      ...this.home?.metrics(),
      LEC_Prox1: mean(this.lec, (a) => a.state.protein.Prox1),
      LEC_Lyve1: mean(this.lec, (a) => a.state.protein.Lyve1),
      LEC_STAT1: avg('STAT1'),
      LEC_growth: avg('Growth'),
      LEC_density: avg('density'),
      LEC_diameter: avg('diameter'),
      LEC_permeability: avg('permeability'),
      LEC_birth_s: avg('birth'),
      LEC_death_s: avg('death'),
      relative_conductance: mean(this.lec, (a) => this.f.lymph[a.i]),
      ...Object.fromEntries(
        this.f.mobile.map((m) => ['mean_' + m.id, mean(g.active, (i) => m.c[i])]),
      ),
    }
  }
}
export function model(
  input = {},
  atlas = {},
  ref = {},
  extra = {},
  conditioning = null,
  forecast = null,
) {
  const options = settings(input)
  if (options.mode === 'twin' && !conditioning)
    throw Error('Load a registered spatial reference first.')
  if (options.mode === 'emergence' && conditioning)
    throw Error('Emergence cannot use a spatial prior')
  if (options.anatomicalStart && (conditioning || options.mode !== 'emergence'))
    throw Error('Choose either an initial template or a registered reference')
  const material = options.bankF
    ? matched(options.bankF, options.bankP, options.anatomicalStart ? banks : undefined)
    : initial
  const init = options.anatomicalStart ? prepattern(material) : material
  return new Organ(
    { quickContact: true, ...options },
    atlas,
    ref,
    init,
    new Coupling(options, extra, ref, conditioning, forecast),
  )
}
