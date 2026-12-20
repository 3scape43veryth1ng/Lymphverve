import { markerInput, stromalPrior } from '../v18/signals.js'
import { Physiology, summary } from '../v17/maintenance.js'
import { Traffic } from '../v16/traffic.js'
import { feedback, release } from './feedback.js'
// Local exchange model. No routing to a simulated second organ, no target population.
import { Human, cells, groups, s, random } from '../v14/model.js'
import { solid, adjacent, assemble, moveVolume, place, compartment } from './solid.js'
import { Mesh, advect } from './fields.js'
import maps from './maps.json' with { type: 'json' }
export { maps }
const N = s.xy.length
const neighbors = Array.from({ length: N }, () => [])
for (const [i, j] of s.edges) {
  neighbors[i].push(j)
  neighbors[j].push(i)
}
const clamp = (x) => Math.max(0, Math.min(1, x))
function sampler(weights) {
  let total = 0
  const cdf = weights.map((w) => (total += w))
  if (!total) return null
  return (rng) => {
    const target = rng() * total
    let i = 0,
      j = cdf.length - 1
    while (i < j) {
      const k = (i + j) >> 1
      if (cdf[k] <= target) i = k + 1
      else j = k
    }
    return i
  }
}
function events(mean, rng) {
  let k = 0
  while (mean > 15) {
    k += events(15, rng)
    mean -= 15
  }
  let p = 1,
    stop = Math.exp(-mean)
  while ((p *= rng()) > stop) k++
  return k
}
export const paths = [
  'Initial sample',
  'HEV · circulating-like',
  'HEV · early T-like',
  'HEV · early B-like',
  'HEV · activated-like',
  'Afferent · migratory DC',
  'Local GC daughter',
]
export function readRNA(ref, id, gene) {
  if (id < 0 || !ref) return null
  if (!ref.observed) {
    const j = ref.genes?.indexOf(gene) ?? -1
    return j < 0 ? null : { count: null, value: ref.expression[id][j] }
  }
  const a = ref.observed,
    j = a.symbols.indexOf(gene)
  if (j < 0) return null
  let lo = a.ptr[id],
    hi = a.ptr[id + 1]
  while (lo < hi) {
    let mid = (lo + hi) >> 1
    if (a.index[mid] < j) lo = mid + 1
    else hi = mid
  }
  const value = lo < a.ptr[id + 1] && a.index[lo] === j ? a.counts[lo] : 0
  return { count: value, value: Math.log1p((1e4 * value) / ref.rows[id][4]) }
}
function makeRNA(ref) {
  if (!ref?.expression) return null
  const columns = Object.fromEntries(ref.genes.map((k, j) => [k, j]))
  function score(id, gene) {
    if (id < 0 || columns[gene] === undefined) return null
    const x = ref.expression[id][columns[gene]]
    return x / (1 + x)
  }
  const info = ref.rows.map(([t], id) => {
    const mean = (...genes) => {
      const a = genes.map((g) => score(id, g)).filter((x) => x !== null)
      return a.length ? a.reduce((x, y) => x + y, 0) / a.length : 0
    }
    return {
      id,
      t,
      ...(ref.direct ? markerInput(ref.states[t], (gene) => score(id, gene)) : {}),
      group: ref.types[t],
      state: ref.states[t],
      pt: ref.pt?.[id] ?? null,
      lt: mean('LTB'),
      tnf: mean('TNF'),
      help: mean('CD40LG', 'ICOS', 'IL21'),
      sell: mean('SELL'),
      integrin: mean('ITGAL', 'ITGB2'),
      ccr7: mean('CCR7'),
      cd69: mean('CD69'),
      egress: mean('S1PR1', 'KLF2'),
      retention: mean('CD69', 'MKI67'),
      homing: mean('CCR7', 'SELL', 'ITGAL'),
      early: mean('TCL1A', 'TCF7', 'LEF1', 'IGHD', 'NT5E', 'CD24'),
      stim: mean('CD38', 'CD83', 'CD69', 'ICOS', 'CD86', 'HLA-DRA'),
      survival: mean('IL7R', 'TNFRSF13C', 'BCL2'),
      receptors: ['CXCR5', 'CCR7', 'CCR7', 'CXCR4'].map((k) => score(id, k)),
    }
  })
  const adjacent = info.map(() => [])
  for (const [i, j] of ref.links ?? []) {
    adjacent[i].push(j)
    adjacent[j].push(i)
  }
  // A local import may have a diffusion coordinate but no stored edges.
  if (!ref.links) {
    for (const group of ['B', 'CD4', 'CD8']) {
      const sorted = info
        .filter((r) => r.group === group && r.pt !== null)
        .sort((a, b) => a.pt - b.pt)
      sorted.forEach(
        (r, i) =>
          (adjacent[r.id] = sorted
            .slice(Math.max(0, i - 2), i + 3)
            .map((k) => k.id)
            .filter((id) => id !== r.id)),
      )
    }
  }
  return { info, adjacent }
}
const typed = {
  xy: [Float32Array, 3],
  v: [Float32Array, 3],
  origin: [Float32Array, 3],
  type: [Int16Array, 1],
  spot: [Int32Array, 1],
  g: [Int16Array, 1],
  bias: [Float32Array, 4],
  start: [Int32Array, 1],
  alive: [Uint8Array, 1],
  rna: [Int32Array, 1],
  mobility: [Float32Array, 1],
  path: [Uint8Array, 1],
  birth: [Int32Array, 1],
  end: [Int32Array, 1],
  statePosition: [Float32Array, 1],
  partner: [Int32Array, 1],
  bound: [Uint8Array, 1],
  signal: [Float32Array, 1],
  minutesBound: [Int32Array, 1],
  visited: [Int32Array, 1],
  stage: [Uint8Array, 1],
  firstProbe: [Int32Array, 1],
  pred: [Int32Array, 1],
}
export class LocalNode extends Human {
  constructor(data = cells, opts = {}) {
    super(data, opts)
    if (opts.reference?.direct)
      throw Error('Direct RNA cohorts cannot be used as a template library')
    this.ref = data.expression ? data : (opts.reference ?? null)
    this.uniqueRows = Boolean(data.direct || opts.uniqueRows)
    this.measured = this.ref === data
    this.rnaModel = makeRNA(this.ref)
    this.whole = opts.whole ?? false
    this.free = this.whole && (opts.free ?? true)
    this.compliant = opts.compliant ?? true
    this.scale = 1
    this.volumeRatio = 1
    this.stressBulk = 0
    this.domain = this.whole ? solid : s
    this.neighbors = this.whole ? adjacent : neighbors
    this.mesh = new Mesh(maps, random(this.seed ^ 0xce514), this.domain)
    this.mesh.dynamic = opts.dynamic ?? true
    this.mesh.permissive.forEach(
      (_, i) => (this.mesh.permissive[i] = 1 / (1 + 0.35 * this.mesh.collagen[i])),
    )
    this.fields = this.mesh.released.slice(0, 5).map((v) => Float64Array.from(v))
    this.il7 = Float64Array.from(this.mesh.released[5])
    this.initial = this.rows.length
    this.active = this.initial
    this.open = opts.open ?? true
    this.inflow = opts.inflow ?? 1
    this.outflow = opts.outflow ?? 1
    this.stimulation = opts.stimulation ?? 0
    this.slots = opts.slots ?? 2
    this.responsive = opts.responsive ?? true
    this.entryScale = 1
    this.support = new Float64Array(N)
    this.ltLoad = new Float64Array(N)
    this.trafficRng = random(this.seed ^ 0x2f2633)
    this.profileRng = random(this.seed ^ 0x532064)
    this.contactRng = random(this.seed ^ 0x657534)
    this.grow(this.initial + 256)
    this.bcount = new Float64Array(N)
    this.tcount = new Float64Array(N)
    this.counters = {
      entered: 0,
      exited: 0,
      deaths: 0,
      contacts: 0,
      blocked: 0,
      byPath: paths.map(() => 0),
      byGroup: groups.map(() => [0, 0, 0]),
    }
    this.log = []
    this.library = this.data.types.map((g, t) => {
      if (this.measured) return []
      const state = this.data.states[t]
      const candidates = this.rnaModel?.info.filter((a) => a.group === g) ?? []
      const same = candidates.filter((a) => a.state === state)
      // Unsupported labels stay missing. A broad label permits a lineage proxy.
      return state === 'Unspecified' ? candidates : same
    })
    const supply = Array.from({ length: paths.length }, () => [])
    const weights = supply.map(() => [])
    const add = (k, h, p) => {
      supply[k].push(h)
      weights[k].push(p)
    }
    for (let h = 0; h < this.initial; h++) {
      this.initialize(h, 0)
      const a = this.profile(h),
        t = this.type[h],
        g = this.data.types[t],
        state = this.data.states[t]
      if ((this.free || this.uniqueRows) && ['GC', 'Tfh', 'Tfr'].includes(a?.state ?? state))
        continue
      const entry = 0.3 + (a?.homing ?? 0.2)
      if (['T', 'CD4', 'CD8', 'Treg', 'B', 'NK'].includes(g)) {
        if (!['GC', 'Tfh', 'Activated', 'Cytotoxic'].includes(state)) add(1, h, entry)
        if (state === 'Naive' && ['CD4', 'CD8', 'T', 'B'].includes(g)) {
          add(g === 'B' ? 3 : 2, h, entry * (0.1 + (a?.early ?? 0)))
        }
        if (
          g !== 'NK' &&
          (['Activated', 'Cytotoxic'].includes(state) ||
            (a && a.stim > 0.15 && state !== 'Naive' && state !== 'GC' && state !== 'Tfh'))
        )
          add(4, h, 0.1 + (a?.stim ?? 0))
      }
      if (g === 'DC' && !/plasmacytoid|pDC/i.test(this.data.categories.type[t]))
        add(5, h, 0.08 + (a?.receptors[1] ?? 0.15))
    }
    this.supply = supply
    this.pick = weights.map(sampler)
    this.hev = sampler(this.mesh.hev.map((v) => v * v))
    this.homing = sampler(this.mesh.hev.map((v, i) => v * v * (0.15 + this.fields[2][i])))
    this.afferent = this.whole
      ? sampler(solid.inlet)
      : sampler(this.mesh.lymph.map((v, i) => v * (s.xy[i][2] < 650 ? 1 : 0.04)))
    this.poolSize = supply[1].length + supply[5].length
    this.dcAt = Array.from({ length: N }, () => [])
    this.dcLoad = new Map()
    // The broad Tabula annotations lack a GC label. Only an explicit borrowed
    // GC or Tfh profile can refine those agents' starting site, never their identity.
    if (this.free && !this.measured && !this.mixed && this.ref?.spatialTypes) {
      const rng = random(this.seed ^ 0x51293)
      const priors = new Map()
      for (let h = 0; h < this.initial; h++) {
        const a = this.profile(h)
        if (!['GC', 'Tfh'].includes(a?.state)) continue
        const col = s.types.indexOf(this.ref.spatialTypes[a.t])
        if (col === -1) continue
        if (!priors.has(col)) priors.set(col, sampler(s.abundance.map((row) => row[col])))
        if (!priors.get(col)) continue
        this.density[this.spot[h]]--
        this.start[h] = this.spot[h] = priors.get(col)(rng)
        this.density[this.spot[h]]++
      }
    }
    if (this.whole && this.data.direct && !this.mixed) {
      const rng = random(this.seed ^ 0x682e3)
      const priors = this.data.states.map((state) => {
        const values = stromalPrior(summary.fields, state)
        return values ? sampler(values) : null
      })
      for (let h = 0; h < this.initial; h++) {
        const sample = priors[this.type[h]]
        if (!sample) continue
        this.density[this.spot[h]]--
        this.start[h] = this.spot[h] = sample(rng)
        this.density[this.spot[h]]++
      }
    }
    if (this.whole) assemble(this)
    if (this.free) release(this)
    if (opts.traffic && !this.whole) throw Error('Cortical exchange requires a volume')
    if (opts.traffic) this.traffic = new Traffic(this, opts)
    if (opts.physiology) this.physiology = new Physiology(this, opts)
    this.recordEvents = opts.recordEvents ?? true
    this.occupancy()
    if (this.free) feedback(this)
    if (this.responsive) this.refreshEntry()
  }
  grow(length) {
    for (const [name, [C, stride]] of Object.entries(typed)) {
      const v = new C(length * stride)
      if (this[name]) v.set(this[name])
      this[name] = v
    }
  }
  initialize(h, route, prototype = -1) {
    const id = this.rows[h],
      t = id === null ? this.type[prototype] : this.data.rows[id][0]
    this.type[h] = t
    this.g[h] = this.groups[t]
    const pool = this.library[t]
    this.rna[h] =
      this.uniqueRows && route !== 0
        ? -1
        : prototype >= 0
          ? this.rna[prototype]
          : this.measured
            ? id
            : pool.length
              ? pool[Math.floor(this.profileRng() * pool.length)].id
              : -1
    this.path[h] = route
    this.alive[h] = 1
    this.birth[h] = this.minute
    this.end[h] = -1
    this.mobility[h] = 1
    this.partner[h] = -1
    const a = this.profile(h)
    this.statePosition[h] = a?.pt ?? NaN
    this.pred[h] = -1
    for (let k = 0; k < 4; k++) {
      const v = a?.receptors[k],
        baseline = this.priors[t].sensitivities[k]
      this.bias[4 * h + k] = v == null ? baseline : 0.65 * baseline + 0.35 * v
    }
  }
  profile(h) {
    return this.rnaModel?.info[this.rna[h]]
  }
  emit(route, prototype) {
    const h = this.rows.length
    if (h >= this.alive.length) this.grow(Math.ceil(1.35 * h) + 128)
    const rng = this.trafficRng
    const i = (
      route === 5
        ? this.afferent
        : rng() < (this.uniqueRows ? 0.25 : (this.profile(prototype)?.homing ?? 0.25))
          ? this.homing
          : this.hev
    )(rng)
    if (this.traffic && route !== 5 && !this.traffic.admit(this, prototype, i)) return
    this.rows.push(this.uniqueRows ? null : this.rows[prototype])
    this.initialize(h, route, prototype)
    this.spot[h] = this.start[h] = i
    if (this.whole) place(this, h, i, rng)
    else {
      const [x, y, z] = s.xy[i]
      this.xy[3 * h] = x + (rng() - 0.5) * 56
      this.xy[3 * h + 1] = y + (rng() - 0.5) * 56
      this.xy[3 * h + 2] = (2 * rng() - 1) * z
    }
    this.origin.set(this.xy.subarray(3 * h, 3 * h + 3), 3 * h)
    this.density[i]++
    this.active++
    this.counts[this.g[h]]++
    const c = this.counters
    c.entered++
    c.byPath[route]++
    c.byGroup[this.g[h]][0]++
    if (this.recordEvents)
      this.log.push([
        this.minute,
        h + 1,
        'entry',
        paths[route],
        groups[this.g[h]],
        s.barcodes[i],
        this.uniqueRows && route ? '' : this.rows[h] + 1,
      ])
  }
  remove(h, death = false) {
    if (!this.alive[h]) throw Error('Repeated exit')
    this.alive[h] = 0
    this.end[h] = this.minute
    this.active--
    this.counts[this.g[h]]--
    this.density[this.spot[h]]--
    const c = this.counters
    if (death) c.deaths++
    else c.exited++
    c.byGroup[this.g[h]][death ? 2 : 1]++
    if (this.recordEvents)
      this.log.push([
        this.minute,
        h + 1,
        death ? 'loss' : 'lymphatic exit',
        paths[this.path[h]],
        groups[this.g[h]],
        s.barcodes[this.spot[h]],
        this.uniqueRows && this.path[h] ? '' : this.rows[h] + 1,
      ])
  }
  // Hypothesized local endothelial support. DC occupancy and CCL21 act on both
  // relative destination weights and the total opportunity for HEV arrest.
  refreshEntry() {
    let baseline = 0,
      conditioned = 0
    for (let i = 0; i < N; i++) {
      let dc = this.dcAt[i].length
      for (const j of this.neighbors[i]) dc += 0.5 * this.dcAt[j].length
      const w = this.mesh.hev[i] ** 2
      this.support[i] =
        w *
        (this.physiology ? 0.65 + 0.7 * this.physiology.x.adhesion[i] : 1) *
        (0.8 + 0.3 * clamp(this.fields[2][i]) + (0.2 * dc) / (1 + dc))
      baseline += w
      conditioned += this.support[i]
    }
    this.entryScale = conditioned / baseline
    this.hev = sampler(Array.from(this.support))
    this.homing = sampler(Array.from(this.support, (v, i) => v * (0.15 + this.fields[2][i])))
  }
  recruit() {
    const rng = this.trafficRng
    // Fixed external exposure scale, independent of the current cell deficit.
    // Fractions are scenario intensities. Absent source classes produce no arrivals.
    const rates = [
      0,
      0.00093,
      0.000027,
      0.000042,
      0.00004 + 0.00016 * this.stimulation,
      0.000008 + 0.000025 * this.stimulation,
    ]
    this.physiology?.recruit(this, events)
    for (let route = this.physiology ? 5 : 1; route < rates.length; route++) {
      if (!this.pick[route]) continue
      const count = events(
        this.inflow * this.poolSize * rates[route] * (route === 5 ? 1 : this.entryScale),
        rng,
      )
      for (let k = 0; k < count; k++) {
        const parent = this.supply[route][this.pick[route](rng)]
        this.emit(route, parent)
      }
    }
  }
  occupancy() {
    this.bcount.fill(0)
    this.tcount.fill(0)
    this.ltLoad.fill(0)
    for (const list of this.dcAt) list.length = 0
    this.dcLoad.clear()
    for (let h = 0; h < this.rows.length; h++)
      if (this.alive[h]) {
        const i = this.spot[h],
          g = this.g[h]
        if (g <= 4) this.ltLoad[i] += this.profile(h)?.lt ?? 0
        if (g === 0) this.bcount[i]++
        if (g >= 1 && g <= 4) this.tcount[i]++
        if (g === 8) {
          this.dcAt[i].push(h)
          this.dcLoad.set(h, 0)
        }
      }
  }
  contacts() {
    const rng = this.contactRng
    const m = this.rows.length
    for (let h = 0; h < m; h++)
      if (this.alive[h] && this.partner[h] >= 0) {
        const j = this.partner[h]
        if (!this.alive[j] || !this.bound[h] || this.distance2(h, j) > 55 ** 2) {
          this.partner[h] = -1
          this.bound[h] = 0
        } else this.dcLoad.set(j, this.dcLoad.get(j) + 1)
      }
    // Randomize access each minute so that the order of the cell table confers no advantage.
    const start = Math.floor(rng() * m)
    for (let q = 0; q < m; q++) {
      const h = (start + q) % m
      if (!this.alive[h] || this.stage[h] || this.g[h] < 1 || this.g[h] > 4) continue
      const spot = this.spot[h]
      this.signal[h] *= 0.97
      if (this.partner[h] < 0) {
        const check = (i) => {
          for (const j of this.dcAt[i]) {
            if (this.distance2(h, j) > 45 ** 2) continue
            if (this.dcLoad.get(j) >= this.slots) {
              this.counters.blocked++
              continue
            }
            if (rng() > 0.32 + 0.2 * this.stimulation) continue
            this.dcLoad.set(j, this.dcLoad.get(j) + 1)
            this.partner[h] = j
            this.bound[h] = 2 + Math.floor(7 * rng())
            this.counters.contacts++
            return true
          }
          return false
        }
        if (!check(spot)) for (const i of this.neighbors[spot]) if (check(i)) break
      }
      this.mobility[h] = 1
      if (this.partner[h] >= 0) {
        this.minutesBound[h]++
        this.bound[h]--
        this.mobility[h] = 0.18
        const dc = this.profile(this.partner[h])
        const input =
          (this.stimulation * (0.2 + (dc?.stim ?? 0.15))) / (1 + 0.05 * this.tcount[spot])
        this.signal[h] = clamp(this.signal[h] + input * 0.08)
      }
    }
  }
  distance2(a, b) {
    return (
      this.scale ** 2 *
      ((this.xy[3 * a] - this.xy[3 * b]) ** 2 +
        (this.xy[3 * a + 1] - this.xy[3 * b + 1]) ** 2 +
        (this.xy[3 * a + 2] - this.xy[3 * b + 2]) ** 2)
    )
  }
  updateState(h) {
    const a = this.profile(h)
    if (!a || a.pt == null) return
    const adjacent = this.rnaModel.adjacent[a.id]
    const site = this.spot[h],
      b = this.g[h] === 0
    const cue = b ? this.mesh.help[site] * this.fields[0][site] : this.signal[h]
    const local = b ? this.mesh.B[site] : this.mesh.T[site]
    const target = clamp(a.pt + 0.2 * (local - 0.5) + 0.35 * cue)
    let best = Infinity,
      next = -1
    for (const j of adjacent) {
      const candidate = this.rnaModel.info[j]
      if (candidate.pt === null) continue
      const cost = Math.abs(candidate.pt - target) + 0.18 * Math.abs(candidate.pt - a.pt)
      if (cost < best) {
        best = cost
        next = j
      }
    }
    if (next < 0) return
    this.pred[h] = next
    const p = this.rnaModel.info[next].pt
    const goal = Math.min(Math.max(p, a.pt), Math.max(Math.min(p, a.pt), target))
    this.statePosition[h] += 0.12 * (goal - this.statePosition[h])
    // The observed reference stays fixed. Only the interpolated response is used for movement.
    const blend = this.mix(h)
    for (let k = 0; k < 4; k++) {
      const u = a.receptors[k],
        v = this.rnaModel.info[next].receptors[k]
      if (u != null && v != null)
        this.bias[4 * h + k] =
          0.65 * this.priors[this.type[h]].sensitivities[k] + 0.35 * ((1 - blend) * u + blend * v)
    }
  }
  mix(h) {
    const j = this.pred[h]
    if (j < 0) return 0
    const start = this.profile(h).pt,
      denom = this.rnaModel.info[j].pt - start
    return denom ? clamp((this.statePosition[h] - start) / denom) : 0
  }
  estimate(h, gene) {
    const a = readRNA(this.ref, this.rna[h], gene)
    if (!a) return null
    const b = readRNA(this.ref, this.pred[h], gene)
    return { observed: a, predicted: b ? a.value + (b.value - a.value) * this.mix(h) : null }
  }
  exchange() {
    if (this.traffic) return this.traffic.exchange(this)
    const r = this.trafficRng
    for (let h = 0; h < this.rows.length; h++) {
      if (!this.alive[h]) continue
      if (this.minute % 10 === 0) this.updateState(h)
      if (!this.open) continue
      const g = this.g[h]
      if (g > 6 || g === 5) continue
      const a = this.profile(h),
        i = this.spot[h]
      const gate = this.mesh.lymph[i]
      if (gate > 0.45) this.visited[h]++
      const recovery = this.path[h] === 0 ? 1 : 1 - Math.exp(-(this.minute - this.birth[h]) / 90)
      const retention =
        (1 - (a?.retention ?? 0) * 0.7) *
        (1 - 0.9 * this.signal[h]) *
        (this.partner[h] >= 0 ? 0 : 1)
      const exit = this.outflow * 0.004 * gate * recovery * retention * (0.55 + (a?.egress ?? 0.1))
      const support = (g === 0 ? this.fields[4][i] : this.il7[i]) * (0.5 + (a?.survival ?? 0.1))
      const loss = 0.000009 / (1 + 3 * support)
      if (r() < -Math.expm1(-exit - loss)) this.remove(h, r() < loss / (loss + exit))
    }
    if (this.open) this.recruit()
  }
  advance(minutes = 1) {
    for (let t = 0; t < minutes; t++) {
      this.occupancy()
      if (this.minute % 5 === 0) {
        if (this.free) feedback(this)
        this.traffic?.update(this)
        this.mesh.update(this.density, this.bcount, this.tcount, this.ltLoad)
        if (this.responsive) this.refreshEntry()
      }
      for (let j = 0; j < 2; j++)
        advect(
          this.il7,
          this.delta,
          this.mesh.fluid,
          this.rate,
          this.mesh.released[5],
          0.018,
          true,
          this.domain,
          this.mesh.bulk,
          this.mesh.perfusion,
        )
      this.contacts()
      if (this.whole) moveVolume(this)
      else super.advance(1)
      this.exchange()
    }
  }
  info(h) {
    const base = super.info(h)
    if (this.free) base.position = base.position.map((x) => x * this.scale)
    if (this.whole) base.region = compartment(base.i, this.domain)
    return {
      ...base,
      record: base.id,
      h5adRow: this.data.sourceRows?.[this.rna[h]] ?? null,
      agent: h,
      source: paths[this.path[h]],
      refId: this.rna[h],
      rnaPt: this.profile(h)?.pt ?? null,
      estimatedPt: Number.isFinite(this.statePosition[h]) ? this.statePosition[h] : null,
    }
  }
}
