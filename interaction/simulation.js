import { config } from './params.js'
import { Network, initialize } from './network.js'
import { initStroma, develop, emit } from '../follicle/stroma.js'
import { DT, H, M, Grid, clamp, flow, transport, radius2, shifts } from '../mouse/flow.js'
import { measure } from '../mouse/stats.js'
export const types = ['T 세포', 'B 세포', '수지상세포', '대식세포', '형질세포', 'FRC', 'NK 세포']
export const codes = ['T', 'B', 'DC', 'MAC', 'PC', 'FRC', 'NK']
export const colors = ['#43e5e0', '#b294ff', '#ffbb58', '#ff728d', '#7eabff', '#96da87', '#fc91d8']
export const defaults = {
  ...config,
  gain: 1,
  localExtra: 1,
  mechanism: 1,
  spatial: 1,
  fdc: 1,
  tnf: 1,
  cxcr5: 1,
  hetero: 1,
  induction: 1,
  dp: 15,
  mu: 1,
  k: 8,
  diff: 1,
  noise: 1,
  taxis: 1,
  adh: 0.5,
  source: 1,
  seed: 42,
  n: 4000,
  feedback: 1,
  locality: 1,
  ackr: 1,
  entry: 1,
  egress: 1,
  elastic: 1,
  clec: 1,
  guidance: 1,
  cap: 1,
}
export const signalNames = ['ERK1/2', 'AKT', 'STAT3', 'NF-κB', 'LCK']
export const grid = new Grid()
export class Random {
  constructor(seed) {
    this.seed = seed >>> 0
    this.spare = null
  }
  next() {
    let t = (this.seed = (this.seed + 0x6d2b79f5) >>> 0)
    t = Math.imul(t ^ (t >>> 15), t | 1)
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61)
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296
  }
  norm() {
    if (this.spare !== null) {
      const z = this.spare
      this.spare = null
      return z
    }
    const a = 6.28318530718 * this.next(),
      r = Math.sqrt(-2 * Math.log(1 - this.next()))
    this.spare = r * Math.sin(a)
    return r * Math.cos(a)
  }
  pick(arr) {
    return arr[Math.floor(this.next() * arr.length)]
  }
}
const radii = [4.4, 4.8, 7.4, 8, 6, 6.5, 5],
  vel = [0.18, 0.116, 0.053, 0.032, 0.046, 0, 0.145]
const receptors = [
  [1, 0.11],
  [0.21, 1],
  [0.85, 0.03],
  [0.15, 0.09],
  [0.06, 0.2],
  [0, 0],
  [0.25, 0.04],
]
const zeros = () => new Float64Array(M)
const stepRelax = (x, target, tau) => x + (target - x) * (1 - Math.exp(-DT / tau))
const occ = (c, k) => c / (k + c)

export const genes = [
  'Fos',
  'Egr1',
  'Socs3',
  'Nfkbia',
  'Cxcl13',
  'Ccl21a',
  'Ccl19',
  'Cr2',
  'Tnfsf11',
  'Mfge8',
]
const initialWeights = [0.43, 0.33, 0.048, 0.043, 0.021, 0.1, 0.028]
function create(seed, id, t, x, y, z) {
  // Every cell owns its motility and exit noise streams. Events involving
  // other cells cannot shift the order of its random draws.
  const rand = new Random(seed ^ Math.imul(id + 17, 0x71823e1))
  return {
    id,
    uid: id,
    t,
    x,
    y,
    z,
    x0: x,
    y0: y,
    z0: z,
    idx: grid.at(x, y, z),
    rad: radii[t] * (0.92 + 0.16 * rand.next()),
    rand,
    ux: rand.norm(),
    uy: rand.norm(),
    uz: rand.norm(),
    fx: 0,
    fy: 0,
    fz: 0,
    contacts: 0,
    speed: 0,
    path: 0,
    signal: [0, 0, 0, 0, 0],
    rna: Array(10).fill(0),
    ligand: [0, 0, 0, 0],
    recept: [0, 0],
    available: 1,
    focus: 0,
    tone: 1,
    strain: 0,
    tension: 0,
    yap: 0,
    clec: 0,
    degree: 0,
    neighbors: [],
    birth: 0,
    track: 0,
    tag: 0,
    effector: false,
    partner: null,
    lockUntil: 0,
    support: 0,
    icos: 0,
    il21: 0,
    cd40: 0,
    help: 0,
    bcl: 0,
    tether: 0,
    lastHelp: 0,
    duration: 0,
    c7: 1,
    x5: 1,
    directLT: 0,
    reached: false,
    marker: null,
    near: 0,
    owner: null,
    other: null,
    lambda: 0,
    oldx: 0,
    oldy: 0,
    oldz: 0,
    w: null,
    lt: 0,
    tnf: 0,
    mature: 0,
    niche: 0,
    sub: 1,
    program: 0,
    multiplier: 1,
    dc: 0,
    visits: 0,
    reg: 0,
    rho: 0,
    mx: 0,
    my: 0,
    mz: 0,
    local: 0,
  }
}
export function spawn(cfg, custom) {
  const pos = new Random(cfg.seed),
    label = new Random(cfg.seed ^ 54203),
    cells = []
  for (let i = 0; i < (custom?.length ?? cfg.n); i++) {
    let x,
      y,
      z,
      t = 0
    if (custom) ({ x, y, z, t } = custom[i])
    else {
      do {
        x = 540 * pos.next() - 270
        y = 700 * pos.next() - 350
        z = 396 * pos.next() - 198
      } while (radius2(x, y, z) > 0.945)
      let r = label.next()
      while (t < 6 && (r -= initialWeights[t]) >= 0) t++
    }
    cells.push(create(cfg.seed, i, t, x, y, z))
  }
  return cells
}
const bin = (x, y, z) =>
  Math.floor((x + 320) / 22) + 32 * (Math.floor((y + 398) / 22) + 40 * Math.floor((z + 242) / 22))
const offsets = []
for (let i = -1; i <= 1; i++)
  for (let j = -1; j <= 1; j++) for (let k = -1; k <= 1; k++) offsets.push(i + 32 * j + 1280 * k)
// Passive tracer diagnostic with a separate random stream. This Monte Carlo
// ensemble illustrates transport, it is never added back into the concentration field.
export class Tracers {
  constructor(sim) {
    this.rng = new Random(sim.cfg.seed ^ 91581)
    this.points = Array.from({ length: 720 }, (_, j) => {
      const i = this.rng.pick(grid.free),
        p = grid.pos[i].slice()
      return { species: j % 4, p, tail: [p] }
    })
  }
  step(sim) {
    const { rng } = this
    for (const t of this.points) {
      const D = ([14, 20, 23, 27][t.species] * sim.cfg.diff) / (sim.cfg.mu * sim.scale ** 2)
      const sigma = Math.sqrt(2 * D * DT)
      const p = t.p.map(
        (x, k) => x + (DT / sim.scale ** 2) * grid.sample(sim.hyd.v[k], ...t.p) + sigma * rng.norm(),
      )
      if (radius2(...p) < 0.995) t.p = p
      if (grid.port[grid.at(...t.p)] === -1 && sim.cfg.dp > 0) {
        t.p = grid.pos[rng.pick((this.inlets ??= grid.active.filter((i) => grid.port[i] === 1)))].slice()
        t.tail = []
      }
      t.tail.push(t.p)
      if (t.tail.length > 5) t.tail.shift()
    }
  }
}
// Local springs are built once. Their endpoints, loads and stress-free lengths evolve.
function mesh(nodes) {
  const edges = []
  for (const a of nodes) {
    const list = []
    for (const b of nodes) {
      if (a === b) continue
      const d = Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z)
      if (d > 1 && d < 115) list.push({ b, d })
    }
    list.sort((x, y) => x.d - y.d)
    for (const { b, d } of list.slice(0, 6)) {
      if (b.neighbors.includes(a)) continue
      b.neighbors.push(a)
      a.neighbors.push(b)
      edges.push({ a, b, d, rest: d, strain: 0, force: 0 })
    }
  }
  return edges
}
const bins = []
for (let x = -1; x <= 1; x++)
  for (let y = -1; y <= 1; y++)
    for (let z = -1; z <= 1; z++)
      bins.push([x + y * shifts[1] + z * shifts[2], 1 / (1 + x * x + y * y + z * z)])
export class Simulation {
  constructor(cfg = {}, custom = null) {
    this.cfg = { ...defaults, ...cfg }
    this.custom = custom
    this.time = 0
    this.scale = 1
    this.stress = 0
    this.capsule = 0
    this.arrivals = 0
    this.departures = 0
    this.cells = spawn(this.cfg, custom)
    this.initial = this.cells.length
    this.nodes = this.cells.filter((c) => c.t === 5)
    this.bLT = zeros()
    for (const c of this.nodes) initStroma(c)
    this.edges = mesh(this.nodes)
    this.stress = this.edges.length ? 0.09 : 0
    this.head = new Int32Array(32 * 40 * 24)
    this.next = new Int32Array(14500)
    this.hyd = flow(grid, this.cfg.k, this.cfg.dp, this.cfg.mu)
    this.c = [zeros(), zeros(), zeros(), zeros()]
    this.bound = zeros()
    this.tmp = zeros()
    this.total = zeros()
    this.src = this.c.map(zeros)
    this.pop = types.map(zeros)
    this.tangent = [zeros(), zeros(), zeros()]
    this.dist = new Float64Array(M).fill(Infinity)
    this.net = new Network(this, grid, bins)
    this.index()
    this.guides()
    this.forces()
    this.net.sampleLT()
    this.net.pair()
    // No prearranged ligand background. Each initially equivalent stromal node
    // releases the same amount. Feedback begins only once the run starts.
    this.sources()
    for (let j = 0; j < 35; j++) this.chem()
    for (let j = 0; j < 6; j++) for (const c of this.cells) this.signals(c)
    this.history = [this.metrics()]
  }
  set(key, value) {
    if (key === 'mechanism' && this.cfg[key] !== value) {
      for (const c of this.nodes) {
        initStroma(c)
        c.focus = 0
        c.rna.fill(0, 7, 10)
      }
    }
    this.cfg[key] = value
    if (key === 'mechanism') this.sources()
    if (key === 'k' || key === 'remodelLV') this.net.hydraulics()
    if ((key === 'primed' || key === 'cognate') && !value) this.net.pair()
    if (key === 'mu' || key === 'dp') this.hyd.scale(this.cfg.dp, this.cfg.mu)
    if (key === 'adh' || key === 'cap') this.forces()
  }
  index() {
    this.total.fill(0)
    this.bLT.fill(0)
    for (const f of this.pop) f.fill(0)
    for (let k = 0; k < this.cells.length; k++) {
      const c = this.cells[k],
        i = (c.idx = grid.at(c.x, c.y, c.z))
      c.id = k
      c.reg = grid.region[i]
      this.total[i]++
      this.pop[c.t][i]++
      if (c.t === 1) this.bLT[i] += 0.66 + this.cfg.induction * 1.45 * c.recept[1]
    }
  }
  guides() {
    // Nearest FRC edge and its unsigned tangent at the current lattice scale.
    this.dist.fill(Infinity)
    for (const edge of this.edges) {
      const { a, b } = edge,
        x = b.x - a.x,
        y = b.y - a.y,
        z = b.z - a.z,
        d = Math.hypot(x, y, z) || 1
      for (let t = 0; t <= 1; t += 0.25) {
        const u = a.x + x * t,
          v = a.y + y * t,
          w = a.z + z * t,
          k = grid.at(u, v, w)
        for (const [offset] of bins) {
          const i = k + offset
          if (!grid.mask[i]) continue
          const p = grid.pos[i],
            dd = (u - p[0]) ** 2 + (v - p[1]) ** 2 + (w - p[2]) ** 2
          // The same endpoint is sampled by multiple incident edges.
          // Distances equal to within 1e-9 µm² use stable graph order.
          if (dd >= this.dist[i] - (this.cfg.legacyTie ? 0 : 1e-9)) continue
          this.dist[i] = dd
          this.tangent[0][i] = x / d
          this.tangent[1][i] = y / d
          this.tangent[2][i] = z / d
        }
      }
    }
  }
  sources() {
    this.net.sources()
    for (const a of this.src) a.fill(0)
    for (let index = 0; index < this.nodes.length; index++) {
      const node = this.nodes[index],
        i = node.idx
      // Fixed cyclic permutation of iid stromal labels for the locality null.
      const other = this.nodes[(index + Math.floor(this.nodes.length / 2)) % this.nodes.length]
      const g = this.cfg.locality * node.focus + (1 - this.cfg.locality) * other.focus
      // A continuous chemokine-producing state, not a change of lineage.
      node.rna[4] = 0.06 + 0.94 * g
      node.rna[5] = 1 - 0.87 * g
      node.rna[6] = 0.83 * (1 - 0.76 * g)
      if (this.cfg.mechanism) emit(node, this.cfg.locality ? node : other, this.cfg)
      this.src[0][i] += 0.066 * node.rna[5]
      node.multiplier = this.cfg.mechanism
        ? 1 + (this.cfg.gain - 1) * (this.cfg.locality ? node : other).w[3]
        : 1
      this.src[1][i] += 0.101 * node.rna[4] * node.multiplier
      this.src[3][i] += 0.032 * node.rna[6]
    }
    // Redistribute only the increment. At a fixed state this preserves the
    // entire baseline CXCL13 pattern and the instantaneous total extra flux.
    if (this.cfg.mechanism && !this.cfg.localExtra && this.nodes.length && this.cfg.gain > 1) {
      const extra = this.nodes.reduce((s, c) => s + c.rna[4] * (c.multiplier - 1), 0) / this.nodes.length
      this.src[1].fill(0)
      for (const c of this.nodes) {
        c.multiplier = 1 + extra / c.rna[4]
        this.src[1][c.idx] += 0.101 * (c.rna[4] + extra)
      }
    }
    if (this.cfg.mechanism && !this.cfg.hetero && this.nodes.length) {
      for (const [k, j, m] of [
        [0, 5, 0.066],
        [1, 4, 0.101],
        [3, 6, 0.032],
      ]) {
        const mean =
          this.nodes.reduce((s, c) => s + c.rna[j] * (j === 4 ? c.multiplier : 1), 0) / this.nodes.length
        this.src[k].fill(0)
        for (const c of this.nodes) {
          if (j === 4) c.multiplier = mean / (c.rna[j] || 1)
          else c.rna[j] = mean
          this.src[k][c.idx] += m * mean
        }
      }
    }
    for (const c of this.cells)
      if (c.t === 2 || c.t === 3) this.src[2][c.idx] += 0.012 + 0.023 * c.signal[3]
  }
  remodel() {
    const { elastic, feedback, clec } = this.cfg
    const counts = this.cells.length,
      prev = this.scale
    const load = Math.max(0, counts / this.initial - 1)
    let totalT = 0
    for (const c of this.nodes) {
      const i = c.idx
      let lt = 0,
        b = 0,
        t = 0,
        dc = 0
      for (const [d, w] of bins) {
        b += w * this.pop[1][i + d]
        lt += w * this.bLT[i + d]
        t += w * this.pop[0][i + d]
        dc += w * this.pop[2][i + d]
      }
      // Hypothetical transfer function from local B support to an LTβR-like state.
      // All nodes use identical parameters. T density is a crowding proxy.
      const support = b / (b + 0.58 * t + 1.2)
      const target = feedback * (support ** 5 / (support ** 5 + 0.49 ** 5))
      if (this.cfg.mechanism) develop(c, b, t, this.cfg.processLT ? c.directLT : lt, this.cfg, DT)
      else c.focus = stepRelax(c.focus, clamp(target), 72)
      c.clec = stepRelax(c.clec, occ(dc, 0.9), 38)
      c.tone = stepRelax(c.tone, clamp(1 - 0.72 * clec * c.clec + 0.45 * c.yap, 0.16, 1.4), 64)
      c.strain = 0
      c.tension = 0
      c.mx = c.fx * 0.15 - (c.x - c.x0) * 0.009
      c.my = c.fy * 0.15 - (c.y - c.y0) * 0.009
      c.mz = c.fz * 0.15 - (c.z - c.z0) * 0.009
    }
    for (const e of this.edges) {
      const { a, b } = e,
        x = b.x - a.x,
        y = b.y - a.y,
        z = b.z - a.z,
        l = Math.hypot(x, y, z) || 1
      const strain = (e.strain = (l * this.scale) / e.rest - 1)
      const stress = (e.force = Math.max(0, strain + 0.045 * (a.tone + b.tone)))
      const f = (0.58 * (strain + 0.045 * (a.tone + b.tone) - 0.09)) / l
      a.mx += x * f
      a.my += y * f
      a.mz += z * f
      b.mx -= x * f
      b.my -= y * f
      b.mz -= z * f
      a.strain += strain
      b.strain += strain
      a.tension += stress
      b.tension += stress
      totalT += stress
      e.rest = clamp(
        e.rest + DT * elastic * 0.0015 * (a.yap + b.yap) * (l * this.scale - e.rest),
        e.d * 0.85,
        e.d * 1.35,
      )
    }
    this.stress = totalT / Math.max(1, this.edges.length)
    this.capsule = stepRelax(this.capsule, clamp(6 * (prev - 1)), 530)
    // Reduced isotropic capsule balance, dimensionless loading, accelerated mechanical time.
    const drive =
      load -
      3 * (prev - 1) -
      1.5 * (this.edges.length ? this.stress - 0.09 : 0) -
      this.capsule * (prev - 1) * 4
    this.scale = clamp(prev + elastic * DT * 0.006 * drive, 1, 1.27)
    for (const c of this.nodes) {
      c.strain /= c.neighbors.length || 1
      c.tension /= c.neighbors.length || 1
      c.yap = stepRelax(c.yap, clamp(6 * c.strain + 3 * (c.tension - 0.09)), 120)
      const dx = elastic * DT * clamp(c.mx, -0.18, 0.18),
        dy = elastic * DT * clamp(c.my, -0.18, 0.18),
        dz = elastic * DT * clamp(c.mz, -0.18, 0.18)
      if (radius2(c.x + dx, c.y + dy, c.z + dz) < 0.966) {
        c.x += dx
        c.y += dy
        c.z += dz
        c.speed = (Math.hypot(dx, dy, dz) * this.scale) / DT
        c.path += c.speed * DT
      } else c.speed = 0
    }
    this.dilution = (prev / this.scale) ** 3
    if (this.time % 30 === 0) this.guides()
  }
  chem() {
    this.net.transport()
    const { diff, mu, source, ackr } = this.cfg
    const scale = this.scale
    for (let k = 0; k < 4; k++) {
      const D = ([14, 20, 23, 27][k] * diff) / mu
      const n = Math.ceil((DT * ((6 * D) / H ** 2 + (6 * this.hyd.max) / H + 0.055)) / 0.77)
      const c = this.c[k],
        s = this.src[k],
        dt = DT / n
      for (let m = 0; m < n; m++) {
        transport(grid, this.hyd, c, this.tmp, D, dt / scale ** 2)
        for (const i of grid.active) {
          const dil = m ? 1 : (this.dilution ?? 1)
          let v = c[i] * dil,
            decay = 0.004 + (0.00032 * this.total[i]) / scale ** 3
          if (k === 0 || k === 3) {
            if (grid.region[i] === 1) decay += ackr * (k === 3 ? 0.034 : 0.021)
            decay += (0.00038 * (this.pop[0][i] + 0.2 * this.pop[1][i])) / scale ** 3
          }
          if (k === 0) {
            const bound = this.bound[i] * dil
            const exchange = 0.000093 * v * Math.max(0, 60 - bound) - 0.00012 * bound
            this.bound[i] = bound + dt * (exchange - 0.0008 * bound)
            v -= dt * exchange
          }
          c[i] = (v + (dt * s[i] * source) / scale ** 3) / (1 + dt * decay)
        }
      }
    }
  }
  traffic() {
    const { seed, entry, egress } = this.cfg
    const s = new Random(seed ^ Math.imul(59143, this.time + 1))
    const keep = []
    for (const c of this.cells) {
      if (
        (keep.length || c.id !== this.cells.length - 1) &&
        c.t < 2 &&
        grid.exit[c.idx] &&
        new Random(c.uid ^ seed ^ Math.imul(this.time, 126271)).next() <
          0.008 * egress * (this.cfg.remodelLV ? this.net.capacity[c.idx] : 1) * (1 - 0.55 * c.signal[0])
      ) {
        this.departures++
        continue
      }
      keep.push(c)
    }
    // Shared random stream for potential entrants, independent of current population.
    const expected = this.initial * 0.00019 * DT * entry
    const number = Math.floor(expected + s.next())
    for (let j = 0; j < number && keep.length < Math.min(14000, Math.ceil(this.initial * 1.4)); j++) {
      const [x, y, z] = grid.pos[s.pick(grid.hev)]
      const p = [x + 18 * (s.next() - 0.5), y + 18 * (s.next() - 0.5), z + 18 * (s.next() - 0.5)]
      if (radius2(...p) > 0.945) continue
      const t = s.next() < 0.56 ? 0 : 1
      const q = create(seed, this.initial + this.time * 16 + j, t, ...p)
      initialize(q, seed)
      q.birth = this.time
      this.arrivals++
      keep.push(q)
    }
    this.cells = keep
  }
  forces() {
    const a = this.cells,
      h = this.head,
      n = this.next,
      adh = this.cfg.adh
    h.fill(-1)
    this.pairs = 0
    this.dcPairs = []
    this.net.encounters = []
    for (let j = 0; j < a.length; j++) {
      const c = a[j],
        key = bin(c.x, c.y, c.z)
      c.fx = c.fy = c.fz = c.contacts = c.dc = c.visits = 0
      for (const off of offsets)
        for (let i = h[key + off]; i >= 0; i = n[i]) {
          const b = a[i],
            x = c.x - b.x,
            y = c.y - b.y,
            z = c.z - b.z,
            r = (b.rad + c.rad) / this.scale,
            d2 = x * x + y * y + z * z
          if (d2 > (r + 4) ** 2) continue
          const l = Math.sqrt(d2) || 0.001,
            over = r - l
          if (over > -2) {
            this.pairs++
            if (c.t + b.t === 1 && over * this.scale >= -2)
              this.net.encounters.push(c.t ? [b, c, l] : [c, b, l])
            if (c.t === 0 && b.t === 2) {
              this.dcPairs.push([c, b])
              b.visits++
            }
            if (b.t === 0 && c.t === 2) {
              this.dcPairs.push([b, c])
              c.visits++
            }
            c.contacts += b.t === 2 || b.t === 3 ? 1 : 0.24
            b.contacts += c.t === 2 || c.t === 3 ? 1 : 0.24
          }
          const f = (over > 0 ? 0.072 * over ** 1.5 : -adh * 0.035 * Math.sin(-over * 0.785398)) / l
          c.fx += x * f
          c.fy += y * f
          c.fz += z * f
          b.fx -= x * f
          b.fy -= y * f
          b.fz -= z * f
        }
      n[j] = h[key]
      h[key] = j
    }
    for (const [t, d] of this.dcPairs) t.dc += Math.min(1, this.cfg.cap / d.visits)
  }
  signals(c) {
    const { t, signal: s, ligand: l, recept: r, rna } = c
    for (let k = 0; k < 4; k++) l[k] = grid.sample(this.c[k], c.x, c.y, c.z)
    const b = grid.sample(this.bound, c.x, c.y, c.z)
    c.available = stepRelax(c.available, 1 / (1 + 1.25 * l[3]), 55)
    r[0] = stepRelax(r[0], occ(l[0] + 0.25 * b + l[3], 1.4) * receptors[t][0] * c.available * c.c7, 9)
    r[1] = stepRelax(r[1], occ(l[1], 1.2) * receptors[t][1] * c.x5 * (t === 1 ? this.cfg.cxcr5 : 1), 11)
    const contact = occ(c.contacts, 0.55),
      lig = clamp(r[0] + r[1]),
      il = occ(l[2], 0.72)
    const strain = occ(Math.hypot(c.fx, c.fy, c.fz), 0.09)
    s[4] = stepRelax(
      s[4],
      t === 0 ? clamp(0.8 * occ(c.dc, 0.6) + (c.partner?.t === 1 ? 0.45 : 0)) : 0,
      7,
    )
    const co = t === 0 ? clamp(s[4] + 0.3 * c.icos) : clamp(contact * 0.44 + 0.35 * c.cd40)
    s[0] = stepRelax(s[0], clamp(0.69 * lig + 0.35 * co + 0.14 * strain) / (1 + 0.22 * rna[1]), 18)
    s[1] = stepRelax(s[1], clamp(0.63 * lig + 0.21 * il + 0.25 * co), 24)
    s[2] = stepRelax(s[2], clamp(il + 0.7 * c.il21) / (1 + 0.6 * rna[2]), 32)
    s[3] = stepRelax(
      s[3],
      clamp(0.35 * lig + 0.31 * il + 0.34 * contact + 0.18 * strain + 0.55 * c.cd40) /
        (1 + 0.7 * rna[3]),
      39,
    )
    const h = (x) => (x * x) / (0.25 + x * x)
    rna[0] = stepRelax(rna[0], h(s[0]), 130)
    rna[1] = stepRelax(rna[1], h(0.65 * s[0] + 0.35 * s[1]), 170)
    rna[2] = stepRelax(rna[2], h(s[2]), 230)
    rna[3] = stepRelax(rna[3], h(s[3]), 185)
  }
  move(c) {
    if (c.partner) {
      c.oldx = c.x
      c.oldy = c.y
      c.oldz = c.z
    }
    if (c.t === 5) return
    const { mu, noise, taxis } = this.cfg,
      r = c.rand,
      t = c.t,
      i = c.idx
    const a = 0.956,
      b = 0.29337
    c.ux = a * c.ux + b * r.norm()
    c.uy = a * c.uy + b * r.norm()
    c.uz = a * c.uz + b * r.norm()
    const tang = this.tangent
    const align = c.ux * tang[0][i] + c.uy * tang[1][i] + c.uz * tang[2][i]
    const guide = this.cfg.guidance * Math.exp(-this.dist[i] / 700)
    c.track = guide
    const rho = (c.rho = this.total[i] / (12 * this.scale ** 3)),
      drag = (1 + 0.4 * rho) * mu
    const v = (vel[t] * (1 - 0.42 * occ(c.contacts, 1))) / (1 + 0.28 * rho),
      z0 = v / (Math.hypot(c.ux, c.uy, c.uz) || 1)
    // kBT/(6πμa) at 310 K, reduced by matrix hindrance. Independent of active OU polarity.
    const sigma = noise * Math.sqrt((2 * DT * 0.227 * 0.12) / (c.rad * drag))
    let dx = 0,
      dy = 0,
      dz = 0
    for (let axis = 0; axis < 3; axis++) {
      const d = shifts[axis],
        j = grid.mask[i + d] ? i + d : i,
        k = grid.mask[i - d] ? i - d : i
      let bias = 0
      for (let m = 0; m < 2; m++) {
        const f = this.c[m],
          dg =
            f[j] -
            f[k] +
            (m === 0 ? 0.25 * (this.bound[j] - this.bound[k]) + this.c[3][j] - this.c[3][k] : 0)
        bias +=
          ((m === 0 ? c.available : t === 1 ? this.cfg.cxcr5 : 1) *
            receptors[t][m] *
            (m === 0 ? c.c7 : c.x5) *
            dg) /
          (0.45 + f[i])
      }
      if (t === 1 && c.tag && this.cfg.primed && this.cfg.ox) {
        const ox = this.net.chem[2]
        bias += (0.38 * (ox[j] - ox[k])) / (0.45 + ox[i])
      }
      const f = axis === 0 ? c.fx : axis === 1 ? c.fy : c.fz,
        u = axis === 0 ? c.ux : axis === 1 ? c.uy : c.uz
      const drift =
        (0.065 * this.hyd.v[axis][i]) / this.scale +
        z0 * (u + 0.42 * guide * (align * tang[axis][i] - u * 0.33)) +
        clamp(f, -0.9, 0.9) / drag +
        v * taxis * Math.tanh(2.7 * bias) * (0.45 + c.signal[1])
      const delta = (DT * drift + sigma * r.norm()) / this.scale
      if (axis === 0) dx = delta
      else if (axis === 1) dy = delta
      else dz = delta
    }
    if (radius2(c.x + dx, c.y + dy, c.z + dz) > 0.966) {
      c.ux *= -1
      c.uy *= -1
      c.uz *= -1
      dx = dy = dz = 0
    }
    c.x += dx
    c.y += dy
    c.z += dz
    c.speed = (Math.sqrt(dx * dx + dy * dy + dz * dz) * this.scale) / DT
    c.path += c.speed * DT
  }
  step() {
    if (this.time && this.time % 10 === 0) this.net.sampleLT()
    this.net.update()
    this.remodel()
    this.index()
    this.sources()
    this.chem()
    for (const c of this.cells) {
      this.signals(c)
      this.move(c)
    }
    this.net.couple()
    if ((this.time + DT) % 10 === 0) this.net.vessel()
    this.time += DT
    this.traffic()
    this.index()
    this.forces()
    this.net.pair()
    if (this.time % 10 === 0) this.history.push(this.metrics())
  }
  expression(c, i) {
    return c.rna[i]
  }
  metrics() {
    let e = 0,
      msd = 0,
      m = 0,
      dc = 0,
      focus = 0,
      yap = 0
    for (const c of this.cells) {
      if (c.t !== 5 && !c.birth) {
        msd += (c.x - c.x0) ** 2 + (c.y - c.y0) ** 2 + (c.z - c.z0) ** 2
        m++
      }
      if (c.t === 0 && c.dc > 0) dc++
      focus += c.focus
      yap += c.yap
      e += c.signal[0]
    }
    return {
      time: this.time,
      ...measure(this.cells, this.scale),
      ...this.net.metrics(),
      count: this.cells.length,
      entry: this.arrivals,
      exit: this.departures,
      vol: this.scale ** 3,
      stress: this.stress,
      yap: yap / (this.nodes.length || 1),
      focus: focus / (this.nodes.length || 1),
      dc,
      erk: e / this.cells.length,
      pairs: this.pairs,
      msd: m ? msd / m : null,
    }
  }
}
