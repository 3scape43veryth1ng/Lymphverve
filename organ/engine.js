import { grid8 as g, clamp, H, M, kinds, radius2, inner, distance3 } from './anatomy.js'
import { initial, cell, typicalScale, diameter } from './seed.js'
import { Fluid } from './fluid.js'
import { Random } from '../mouse/simulation.js'
import { defaults as base } from '../atlas/integrate.js'
import kinases from './kinases.json' with { type: 'json' }
export const dt = 2
export const parameters = {
  guard: true,
  seed: 301,
  interval: 2,
  length: 252,
  init: 'access',
  dp: 15,
  k: 8,
  mu: 1.5,
  absorb: 1,
  diff: 1,
  noise: 1,
  adh: 0.55,
  elastic: 1,
  traffic: 1,
  source: 1,
  taxis: 1,
  feedback: 1,
  guidance: 1,
  entry: 1,
  exit: 1,
  kinase: 0.35,
}
export const ranges = {
  dp: [0, 40],
  k: [0.4, 14],
  mu: [0.65, 3],
  absorb: [0, 2],
  diff: [0, 2],
  noise: [0, 2],
  adh: [0, 1.5],
  elastic: [0, 1],
  traffic: [0, 2],
  source: [0, 2],
  taxis: [0, 2],
  feedback: [0, 1],
  guidance: [0, 1],
  entry: [0, 2],
  exit: [0, 2],
  kinase: [0, 1],
}
const cap = (x, K) => x / (x + K)
const relaxation = (h) => (a, b, t) => a + (b - a) * (1 - Math.exp(-h / t))
const hill = (x, k) => (x * x) / (k * k + x * x)
const motility = [0.201, 0.144, 0.046, 0.017, 0]
const R7 = [1, 0.23, 0.83, 0.1, 0],
  R5 = [0.09, 1, 0.02, 0.04, 0]
const lin = (v, a) => v[0] * a.high + v[1] * a.low + v[2] * a.mrc + v[3] * a.fdc
const keys = ['Mapk1', 'Akt1', 'Lck', 'Syk']
export function capacities(ref = {}) {
  return kinds.map((k) =>
    keys.map((gene) => {
      const d = kinases.rows.find((a) => a.gene === gene)
      const val = (r) => ref[r]?.[gene.toUpperCase()] ?? d[r]
      const list = ['B', 'T', 'DC'].map(val)
      return !Number.isFinite(val(k)) || !Math.max(...list)
        ? 1
        : Math.sqrt(val(k) / Math.max(...list))
    }),
  )
}
const dirs = []
for (let z = -1; z < 2; z++)
  for (let y = -1; y < 2; y++) for (let x = -1; x < 2; x++) dirs.push(x + y * 44 + z * 44 * 48)
const bucket = (x, y, z) => ((x + 21) | 0) + ((y + 24) | 0) * 44 + ((z + 16) | 0) * 44 * 48
export const contactLaw = (gap, adh) =>
  gap < 0 ? 0.19 * (-gap) ** 1.5 : gap < 2.25 ? -0.025 * adh * Math.sin((Math.PI * gap) / 2.25) : 0
export function check(key, value) {
  if (!(
    Object.hasOwn(ranges, key) &&
    Number.isFinite(value) &&
    value >= ranges[key][0] &&
    value <= ranges[key][1]
  ))
    throw Error('Out of range ·  ' + key)
}
export function config(input = {}) {
  const cfg = { ...parameters, ...input }
  if (
    ![1, 2].includes(cfg.interval) ||
    !Number.isInteger(cfg.seed) ||
    cfg.seed < 1 ||
    cfg.seed > 2147483647 ||
    ![252, 350, 1000].includes(cfg.length) ||
    !['uniform', 'shuffle', 'access'].includes(cfg.init)
  )
    throw Error('Invalid seed, length or placement.')
  for (const k of ['motionSeed', 'sizeSeed', 'trafficSeed']) {
    if (k in cfg && !(Number.isInteger(cfg[k]) && cfg[k] >= 1 && cfg[k] <= 2147483647))
      throw Error('Invalid ' + k)
  }
  for (const k in ranges) check(k, cfg[k])
  return cfg
}
export class Organ {
  constructor(input = {}, atlas = {}, ref = {}, makeInitial = initial, coupling = null) {
    const cfg = (this.cfg = config(input))
    this.dt = cfg.interval
    this.relax = relaxation(this.dt)
    this.prior = { ...base, ...atlas, ligands: { ...base.ligands, ...atlas.ligands } }
    for (const x of [
      this.prior.bShare,
      this.prior.w19,
      ...Object.values(this.prior.ligands).flat(),
    ])
      if (!Number.isFinite(x) || x < 0 || x > 1)
        throw Error('Integrated data outside supported range')
    this.unit = cfg.length / 700
    this.packet = cfg.length === 1000 ? this.unit / typicalScale : 1
    this.mass = this.packet ** 3
    this.scale = this.unit
    this.effective = this.unit / this.packet
    this.capacity = capacities(ref)
    this.vol = 1
    this.tension = 0.065
    this.resist = 0
    this.entry = 0
    this.exit = 0
    this.time = 0
    this.events = []
    this.rejected = 0
    this.worst = 0
    Object.assign(this, makeInitial(cfg, this.effective, this.prior.bShare))
    this.nextID = this.cells.length + 1
    this.coupling = coupling
    this.fluid = coupling ? coupling.initialize(this) : new Fluid(cfg)
    this.head = new Int32Array(44 * 48 * 32)
    this.next = new Int32Array(this.initial.N * 2)
    this.guide = new Int32Array(M)
    this.guideDist = new Float32Array(M)
    this.along = new Float32Array(M)
    this.fibers()
    this.pairs()
    this.fluid.occupancy(this.cells, this.nodes)
    this.fluid.solve(this.scale, this.mass)
    this.release()
    // Soluble equilibration only, identical initial stromal state in all sites.
    for (let j = 0; j < 36 / this.dt; j++) this.fluid.evolve(this.dt, this.scale)
    for (const c of this.cells) this.signals(c)
    this.history = [this.metrics()]
  }
  set(k, v) {
    check(k, v)
    this.cfg[k] = v
    this.events.push({ s: this.time, key: k, value: v })
    if (['mu', 'dp', 'k', 'absorb'].includes(k)) this.fluid.solve(this.scale, this.mass)
  }
  fibers() {
    const { guide, guideDist: best, nodes } = this
    best.fill(1e9)
    guide.fill(-1)
    for (let l = 0; l < this.edges.length; l++) {
      const e = this.edges[l],
        a = nodes[e.i],
        b = nodes[e.j]
      const x = b.x - a.x,
        y = b.y - a.y,
        z = b.z - a.z,
        L = Math.sqrt(x * x + y * y + z * z) || 1
      e.x = x / L
      e.y = y / L
      e.z = z / L
      for (let f = 0; f <= 1; f += 0.25) {
        const p = a.x + x * f,
          q = a.y + y * f,
          r = a.z + z * f,
          i = g.at(p, q, r)
        for (let tick = -1; tick <= 1; tick++)
          for (let u = -1; u <= 1; u++)
            for (let v = -1; v <= 1; v++) {
              const j = i + tick * 567 + u * 21 + v
              if (!g.mask[j]) continue
              const s = g.pos[j],
                d = (s[0] - p) ** 2 + (s[1] - q) ** 2 + (s[2] - r) ** 2
              if (d < best[j]) {
                best[j] = d
                guide[j] = l
                this.along[j] = f
              }
            }
      }
    }
  }
  pairs() {
    const cells = this.cells,
      head = this.head,
      next = this.next,
      eff = this.scale / this.packet
    head.fill(-1)
    this.coupling?.resetContacts(cells)
    this.contacts = 0
    this.cross = 0
    this.btPairs = 0
    this.maxOver = 0
    this.deep = 0
    this.adhesions = 0
    this.penetrations = []
    const fac = eff / 12.5
    for (let i = 0; i < cells.length; i++) {
      const a = cells[i],
        key = bucket(a.x * fac, a.y * fac, a.z * fac)
      a.fx = a.fy = a.fz = a.n = a.tt = a.bb = a.dc = a.st = a.adh = 0
      for (let k = 0; k < 27; k++) {
        for (let j = head[key + dirs[k]]; j >= 0; j = next[j]) {
          const b = cells[j],
            x = (a.x - b.x) * eff,
            y = (a.y - b.y) * eff,
            z = (a.z - b.z) * eff
          const S = a.rad + b.rad,
            d = x * x + y * y + z * z
          if (d > (S + 2.25) ** 2) continue
          const len = Math.sqrt(d) || 0.000001,
            gap = len - S
          const force =
            contactLaw(gap, this.cfg.adh * (this.coupling ? (a.stick + b.stick) * 0.5 : 1)) / len
          a.fx += force * x
          a.fy += force * y
          a.fz += force * z
          b.fx -= force * x
          b.fy -= force * y
          b.fz -= force * z
          this.maxOver = Math.max(this.maxOver, -gap / S)
          if (gap < -0.25 * S) this.deep++
          if (gap < -0.195 * S) this.penetrations.push(a, b)
          if (gap > 0 && this.cfg.adh) {
            this.adhesions++
            a.adh++
            b.adh++
          }
          if (gap >= 1.35) continue
          this.coupling?.contact(a, b)
          a.n++
          b.n++
          this.contacts++
          if (b.t === 1) a.bb++
          if (a.t === 1) b.bb++
          if (b.t === 0) a.tt++
          if (a.t === 0) b.tt++
          if (b.t === 2) a.dc++
          if (a.t === 2) b.dc++
          if (b.t === 4) a.st++
          if (a.t === 4) b.st++
          if (b.t < 2 && a.t < 2) {
            this.btPairs++
            if (b.t !== a.t) this.cross++
          }
        }
      }
      next[i] = head[key]
      head[key] = i
    }
  }
  // Only the deeply compressed pairs affect the two intermediate corrective
  // moves. Bucket order and final force evaluation are identical to pairs().
  compressed() {
    const { cells, head, next } = this
    const eff = this.scale / this.packet,
      fac = eff / 12.5
    const out = (this.penetrations = [])
    const xyz = (this.packedXYZ ??= new Float64Array(next.length * 4))
    head.fill(-1)
    let maxR = 0
    for (let i = 0; i < cells.length; i++) {
      const a = cells[i],
        ax = a.x,
        ay = a.y,
        az = a.z,
        ar = a.rad
      const X = ax * fac + 21,
        Y = ay * fac + 24,
        Z = az * fac + 16
      const key = (X | 0) + 44 * (Y | 0) + 2112 * (Z | 0)
      // Strictly larger than 0.805*(ar+maxR), in grid units.
      const h = (0.806 * (ar + maxR)) / 12.5 + 1e-8
      const xe = (X + h) | 0,
        ye = (Y + h) | 0,
        ze = (Z + h) | 0
      for (let z = (Z - h) | 0; z <= ze; z++)
        for (let y = (Y - h) | 0; y <= ye; y++) {
          const line = 2112 * z + 44 * y
          for (let x = (X - h) | 0; x <= xe; x++) {
            for (let j = head[line + x]; j >= 0; j = next[j]) {
              const v = 4 * j,
                dx = (ax - xyz[v]) * eff,
                dy = (ay - xyz[v + 1]) * eff,
                dz = (az - xyz[v + 2]) * eff
              const S = ar + xyz[v + 3],
                d = dx * dx + dy * dy + dz * dz
              if (d > 0.65 * S * S) continue
              if ((Math.sqrt(d) || 0.000001) - S < -0.195 * S) out.push(a, cells[j])
            }
          }
        }
      xyz[4 * i] = ax
      xyz[4 * i + 1] = ay
      xyz[4 * i + 2] = az
      xyz[4 * i + 3] = ar
      maxR = Math.max(maxR, ar)
      next[i] = head[key]
      head[key] = i
    }
  }
  release() {
    const lig = this.prior.ligands
    for (const a of this.nodes) {
      a.cx = lin(lig.Cxcl13, a)
      a.c19 = lin(lig.Ccl19, a)
      a.c21 = lin(lig.Ccl21a, a)
    }
    this.fluid.deposit(this.nodes, this.prior.w19, this.vol)
    this.coupling?.release(this)
  }
  stroma() {
    const { cfg, nodes, fluid } = this
    for (const a of nodes) {
      a.loadB = a.bb
      a.loadT = a.tt
      a.loadDC = a.dc
    }
    for (const c of this.cells) {
      if (c.t > 2) continue
      const i = c.i,
        id = this.guide[i]
      if (id < 0) continue
      const e = this.edges[id],
        a = nodes[e.i],
        b = nodes[e.j],
        v = this.along[i]
      const w = 0.52 * Math.exp((-this.guideDist[i] * this.effective ** 2) / 140)
      if (c.t === 1) {
        a.loadB += w * (1 - v)
        b.loadB += w * v
      } else if (c.t === 0) {
        a.loadT += w * (1 - v)
        b.loadT += w * v
      } else {
        a.loadDC += w * (1 - v)
        b.loadDC += w * v
      }
    }
    for (const a of nodes) {
      const local = a.loadB / (a.loadB + a.loadT + 1.25)
      a.lt = this.relax(a.lt, cfg.feedback * local * (0.65 + 0.63 * cap(fluid.c[0][a.i], 0.8)), 430)
      a.tnf = this.relax(a.tnf, cfg.feedback * local, 480)
      a.dcTone = this.relax(a.dcTone, cap(a.loadDC, 0.75), 75)
      this.coupling?.stromal(a, this)
      const gate = hill(a.lt, 0.48) * hill(a.tnf, 0.45)
      a.fdc = clamp(a.fdc + this.dt * ((a.mrc * gate) / 1620 - (a.fdc * (1 - gate)) / 5600))
      a.mrc = clamp(this.relax(a.mrc, hill(a.lt, 0.44) * (1 - a.fdc), 960), 0, 1 - a.fdc)
      a.high = ((1 - a.fdc - a.mrc) * a.loadT) / (a.loadB + a.loadT + 3)
      a.low = Math.max(0, 1 - a.high - a.mrc - a.fdc)
      a.strain = a.traction = 0
      a.mx = 0.34 * a.fx - 0.018 * (a.x - a.bx) * this.effective
      a.my = 0.34 * a.fy - 0.018 * (a.y - a.by) * this.effective
      a.mz = 0.34 * a.fz - 0.018 * (a.z - a.bz) * this.effective
    }
    let avg = 0
    for (const e of this.edges) {
      const a = nodes[e.i],
        b = nodes[e.j],
        L = distance3(a, b),
        len = (L * this.scale) / this.packet
      const strain = (e.strain = len / e.rest - 1)
      const tone = 0.065 * (1 - 0.4 * (a.dcTone + b.dcTone) + 0.18 * (a.yap + b.yap))
      const F = (e.force = strain * (this.coupling ? (a.stiffness + b.stiffness) * 0.5 : 1) + tone)
      const f = (0.63 * (F - 0.065)) / L,
        x = (b.x - a.x) * f,
        y = (b.y - a.y) * f,
        z = (b.z - a.z) * f
      a.mx += x
      b.mx -= x
      a.my += y
      b.my -= y
      a.mz += z
      b.mz -= z
      a.strain += strain
      b.strain += strain
      avg += Math.max(0, F)
      a.traction += Math.max(0, F)
      b.traction += Math.max(0, F)
      e.rest = clamp(
        e.rest + ((cfg.elastic * this.dt) / 640) * (len - e.rest) * (0.12 + a.yap + b.yap),
        0.84 * e.d,
        1.32 * e.d,
      )
    }
    this.tension = avg / this.edges.length
    const old = this.scale
    this.resist = this.relax(this.resist, clamp((old / this.unit - 1) * 6), 550)
    if (this.coupling?.home) this.scale = this.coupling.home.scale(this)
    else {
      const load = this.cells.length / this.initial.N - 1
      const drive =
        load - 1.6 * (this.tension - 0.065) - (3.15 + 4 * this.resist) * (old / this.unit - 1)
      this.scale = clamp(
        old + this.unit * cfg.elastic * this.dt * 0.004 * drive,
        this.unit * 0.99,
        this.unit * 1.16,
      )
    }
    this.vol = (this.scale / this.unit) ** 3
    for (const a of nodes) {
      a.strain /= a.degree
      a.traction /= a.degree
      a.yap = this.relax(a.yap, clamp(5 * a.strain + 3 * (a.traction - 0.065)), 120)
      const f = (cfg.elastic * this.dt * this.packet) / this.scale
      const dx = f * clamp(a.mx, -0.11, 0.11),
        dy = f * clamp(a.my, -0.11, 0.11),
        dz = f * clamp(a.mz, -0.11, 0.11)
      this.tryMove(a, dx, dy, dz)
    }
    if (this.time % 14 === 0) this.fibers()
    return (old / this.scale) ** 3
  }
  tryMove(a, dx, dy, dz) {
    const x = a.x + dx,
      y = a.y + dy,
      z = a.z + dz,
      i = g.at(x, y, z)
    // Lymphocytes may enter drainage sinuses. Cells cannot cross a blood lumen or the capsule.
    if (
      radius2(x, y, z) > (a.t === 3 ? 0.959 : inner) ** 2 ||
      g.insideVessel(x, y, z, i, Math.min(2.25, a.rad * 0.54) / this.effective)
    ) {
      a.u *= -1
      a.v *= -1
      a.w *= -1
      a.speed = 0
      return false
    }
    a.x = x
    a.y = y
    a.z = z
    a.i = i
    const dist = Math.sqrt(dx * dx + dy * dy + dz * dz) * this.scale
    a.path += dist
    a.speed = dist / this.dt
    return true
  }
  signals(a) {
    const { c, bound } = this.fluid,
      i = a.i
    const x = c[0][i],
      r = c[1][i],
      q = c[2][i],
      il = c[3][i],
      t = a.t
    if (this.coupling) this.coupling.receptors(a, this)
    else {
      a.available = this.relax(a.available, 1 / (1 + 0.82 * r), 58)
      a.r7 = this.relax(a.r7, R7[t] * cap(q + r + 0.26 * bound[i], 1.1) * a.available, 9)
      a.r5 = this.relax(a.r5, R5[t] * cap(x, 0.7), 11)
    }
    const v = this.capacity[t],
      A = this.cfg.kinase,
      lig = clamp(a.r5 + a.r7)
    const stress = cap(Math.sqrt(a.fx * a.fx + a.fy * a.fy + a.fz * a.fz), 0.15)
    const src = t === 0 ? v[2] : t === 1 ? v[3] : 1
    a.src = this.relax(
      a.src,
      (1 - A + A * src) * cap(0.7 * a.dc + 0.14 * a.st, 0.6),
      14 + (a.lag?.src ?? 0),
    )
    a.erk = this.relax(
      a.erk,
      clamp((0.72 * lig + 0.33 * a.src + 0.12 * stress) * (1 - A + A * v[0])),
      22 + (a.lag?.erk ?? 0),
    )
    a.akt = this.relax(
      a.akt,
      clamp((0.6 * lig + 0.26 * cap(il, 0.33) + 0.28 * a.src) * (1 - A + A * v[1])),
      28 + (a.lag?.akt ?? 0),
    )
    a.nfk = this.relax(
      a.nfk,
      clamp(t === 4 ? a.lt + 0.18 * stress : 0.38 * lig + 0.46 * a.src + 0.16 * stress),
      46,
    )
    this.coupling?.effector(a, this)
  }
  move(a) {
    const { cfg, fluid: f } = this,
      t = a.t,
      i = a.i,
      r = a.rand
    const phi = Math.exp(-this.dt / 43),
      sig = Math.sqrt(1 - phi * phi)
    a.u = phi * a.u + sig * r.norm()
    a.v = phi * a.v + sig * r.norm()
    a.w = phi * a.w + sig * r.norm()
    const norm = Math.sqrt(a.u * a.u + a.v * a.v + a.w * a.w) || 1
    const edge = this.edges[this.guide[i]],
      align = edge ? edge.x * a.u + edge.y * a.v + edge.z * a.w : 0
    const guide = !edge
      ? 0
      : cfg.guidance * Math.exp((-this.guideDist[i] * this.effective ** 2) / 230)
    const visc = cfg.mu * (1 + 0.06 * a.n)
    // Stokes-Einstein coefficient at 310 K, effective matrix hindrance 0.12.
    const brown = cfg.noise * Math.sqrt((2 * this.dt * 0.227 * 0.12) / (a.rad * this.packet * visc))
    const v = motility[t] / (1 + 0.054 * a.n)
    const drift = (d, u, F, bias) => {
      const z = this.coupling
        ? this.coupling.gradient(a, d, f)
        : f.gradient[d][i] * R5[t] + f.gradient[d + 3][i] * R7[t] * a.available
      const act = (v * (u + 0.55 * guide * bias)) / norm
      const taxi = v * cfg.taxis * (0.51 + a.akt) * Math.tanh(14 * z)
      const slip = 0.052 * f.hyd.v[d][i]
      return (
        (this.dt * (act + taxi + slip + clamp(F / visc, -0.85, 0.85)) + brown * r.norm()) /
        this.scale
      )
    }
    const dx = drift(0, a.u, a.fx, edge ? align * edge.x - a.u * 0.33 : 0),
      dy = drift(1, a.v, a.fy, edge ? align * edge.y - a.v * 0.33 : 0),
      dz = drift(2, a.w, a.fz, edge ? align * edge.z - a.w * 0.33 : 0)
    this.tryMove(a, dx, dy, dz)
  }
  traffic() {
    const { cfg } = this
    if (!cfg.traffic) return
    if (this.coupling?.home) return this.coupling.home.step(this)
    const trafficSeed = cfg.trafficSeed ?? cfg.seed
    const r = new Random(trafficSeed ^ Math.imul(this.time, 262147))
    let keep = 0
    for (const a of this.cells) {
      if (
        a.t < 2 &&
        g.exit[a.i] &&
        rFor(a.uid, trafficSeed, this.time) <
          0.000825 *
            this.dt *
            cfg.traffic *
            cfg.exit *
            (1 - 0.42 * a.erk) *
            (this.coupling ? this.coupling.egress(a) : 1)
      ) {
        this.exit++
        continue
      }
      this.cells[keep++] = a
    }
    this.cells.length = keep
    const n = Math.floor(this.initial.N * cfg.traffic * cfg.entry * 0.000043 * this.dt + r.next())
    for (let j = 0; j < n && this.cells.length < 1.34 * this.initial.N; j++) {
      const gate = Math.floor(r.next() * g.entry.length),
        line = g.entry[gate]
      const t = +(r.next() < this.prior.bShare)
      for (let attempt = 0; attempt < 18; attempt++) {
        const p = r.pick(line.p),
          u = r.norm(),
          v = r.norm(),
          w = r.norm()
        const d =
          (line.r + (4.2 + r.next() * 5) / this.effective) / Math.sqrt(u * u + v * v + w * w)
        const x = p[0] + u * d,
          y = p[1] + v * d,
          z = p[2] + w * d,
          i = g.at(x, y, z)
        if (
          radius2(x, y, z) > inner ** 2 ||
          g.insideVessel(x, y, z, i, 2.25 / this.effective) ||
          g.exit[i]
        )
          continue
        const limit = (6.3 / this.effective) ** 2
        if (this.cells.some((a) => (a.x - x) ** 2 + (a.y - y) ** 2 + (a.z - z) ** 2 < limit))
          continue
        const a = cell(
          cfg.sizeSeed ?? cfg.seed,
          this.nextID++,
          t,
          { x, y, z },
          'HEV entry',
          gate,
          cfg.motionSeed ?? cfg.seed,
        )
        a.birth = this.time
        a.prevX = a.x
        a.prevY = a.y
        a.prevZ = a.z
        this.entry++
        this.cells.push(a)
        break
      }
    }
  }
  step() {
    for (const c of this.cells) {
      c.prevX = c.x
      c.prevY = c.y
      c.prevZ = c.z
    }
    const dil = this.stroma(),
      f = this.fluid
    f.occupancy(this.cells, this.nodes)
    if (this.time && this.time % 30 === 0) f.solve(this.scale, this.mass)
    this.release()
    f.evolve(this.dt, this.scale, dil)
    f.tracerStep(this.dt, this.scale)
    this.coupling?.respond(this)
    for (const a of this.cells) {
      this.signals(a)
      if (a.t !== 4) this.move(a)
    }
    this.time += this.dt
    this.traffic()
    if (this.cells.length > this.next.length) {
      this.next = new Int32Array(this.cells.length * 2)
      this.packedXYZ = null
    }
    if (this.cfg.quickContact) this.compressed()
    else this.pairs()
    // Short-range steric correction limits penetration without imposing cell-type segregation.
    for (let pass = 0; pass < 2 && this.penetrations.length; pass++) {
      for (let j = 0; j < this.penetrations.length; j += 2) {
        const a = this.penetrations[j],
          b = this.penetrations[j + 1]
        const x = a.x - b.x,
          y = a.y - b.y,
          z = a.z - b.z
        const d = Math.sqrt(x * x + y * y + z * z) || 1e-5
        const push = ((a.rad + b.rad) * 0.84 * this.packet) / this.scale - d
        if (push <= 0) continue
        const w1 = a.t === 4 ? this.cfg.elastic * 0.13 : 1,
          w2 = b.t === 4 ? this.cfg.elastic * 0.13 : 1
        if (!w1 && !w2) continue
        for (const [c, w] of [
          [a, w1],
          [b, -w2],
        ]) {
          if (!w) continue
          const dist = (push * w) / (w1 + w2) / d
          const last = c.speed
          if (this.tryMove(c, x * dist, y * dist, z * dist)) {
            c.speed =
              (Math.sqrt((c.x - c.prevX) ** 2 + (c.y - c.prevY) ** 2 + (c.z - c.prevZ) ** 2) *
                this.scale) /
              this.dt
            c.path -= last * this.dt + Math.abs(d * dist) * this.scale - c.speed * this.dt
          } else c.speed = last
        }
      }
      if (this.cfg.quickContact) {
        if (!pass) this.compressed()
      } else this.pairs()
    }
    if (this.cfg.quickContact) this.pairs()
    if (this.cfg.guard && this.maxOver > 0.27) this.rejectDeep()
    this.worst = Math.max(this.worst, this.maxOver)
    if (this.time % 20 === 0) this.history.push(this.metrics())
  }
  // A rejected pair returns to its last admissible material coordinates. This is a
  // numerical bound on soft compression, not a biological adhesion threshold.
  // Iteration can only add cells to the reverted set. A rejected new arrival is
  // withdrawn from the admission count, not removed as an egress event.
  rejectDeep() {
    const reverted = new Set()
    const bound = 0.72
    for (;;) {
      const drop = new Set()
      let changed = false
      for (let j = 0; j < this.penetrations.length; j += 2) {
        const a = this.penetrations[j],
          b = this.penetrations[j + 1]
        if (distance3(a, b) * this.effective >= bound * (a.rad + b.rad)) continue
        for (const q of [a, b]) {
          if (reverted.has(q)) continue
          reverted.add(q)
          changed = true
          this.rejected++
          if (q.birth === this.time && q.birth > 0) {
            drop.add(q)
            continue
          }
          q.x = q.prevX
          q.y = q.prevY
          q.z = q.prevZ
          q.i = g.at(q.x, q.y, q.z)
          q.path = Math.max(0, q.path - this.dt * q.speed)
          q.speed = 0
          q.u *= -1
          q.v *= -1
          q.w *= -1
        }
      }
      if (!changed) break
      if (drop.size) {
        if (this.coupling?.home) for (const a of drop) this.coupling.home.rollback(a, this)
        this.entry -= drop.size
        this.cells = this.cells.filter((q) => !drop.has(q))
      }
      this.pairs()
      if (this.maxOver <= 0.27) break
    }
  }
  segregation() {
    const h = new Int32Array(44 * 48 * 32).fill(-1),
      next = new Int32Array(this.cells.length),
      s = this.scale / this.packet / 20
    let pairs = 0,
      cross = 0,
      b = 0,
      t = 0
    for (let i = 0; i < this.cells.length; i++) {
      const a = this.cells[i]
      if (a.t > 1) continue
      if (a.t) b++
      else t++
      const key = bucket(a.x * s, a.y * s, a.z * s)
      for (let n = 0; n < 27; n++)
        for (let j = h[key + dirs[n]]; j >= 0; j = next[j]) {
          const o = this.cells[j]
          if (((a.x - o.x) ** 2 + (a.y - o.y) ** 2 + (a.z - o.z) ** 2) * s * s > 1) continue
          pairs++
          if (a.t !== o.t) cross++
        }
      next[i] = h[key]
      h[key] = i
    }
    return pairs ? 100 * ((2 * b * t) / ((b + t) * (b + t - 1)) - cross / pairs) : null
  }
  metrics() {
    const h = this.fluid.hyd,
      N = this.cells.length
    const count = (k) => this.cells.filter((c) => c.t === k).length
    const T = count(0),
      B = count(1),
      n = T + B
    let flowSpeed = 0,
      speed = 0,
      near = 0,
      nearT = 0,
      nearB = 0,
      net = 0,
      erk = 0
    for (const a of this.cells) {
      if (a.t < 2) {
        speed += a.speed
        flowSpeed += h.speed[a.i]
        erk += a.erk
        if (g.hevDist[a.i] * this.effective < 10) {
          near++
          if (a.t === 0) nearT++
          else nearB++
        }
      }
      if (a.t === 4) net += Math.sqrt((a.x - a.bx) ** 2 + (a.y - a.by) ** 2 + (a.z - a.bz) ** 2)
    }
    const avg = (x) => x / Math.max(n, 1)
    const expected = (T * (T - 1) + B * (B - 1)) / Math.max(1, n * (n - 1))
    return {
      time_s: this.time,
      within20_pp: this.segregation(),
      N,
      T,
      B,
      DC: count(2),
      Mac: count(3),
      FRC: this.nodes.length,
      entered: this.entry,
      exited: this.exit,
      nearHEV: avg(near),
      nearT: nearT / Math.max(1, T),
      nearB: nearB / Math.max(1, B),
      likeExcess_pp: this.btPairs ? 100 * (1 - this.cross / this.btPairs - expected) : null,
      speed_um_min: avg(speed) * 60,
      flow_um_s: avg(flowSpeed),
      ERK: avg(erk),
      volume: this.vol,
      tension: this.tension,
      displacement_um: (net * this.scale) / this.nodes.length,
      contact: this.contacts,
      adhesive: this.adhesions,
      maxOverlap: this.maxOver,
      peakOverlap: this.worst,
      rejected: this.rejected,
      deep: this.deep,
      inflow: h.influx,
      outflow: h.outflux,
      absorption: h.absorbed,
      fluxError: this.fluid.balance,
      solverUpdates: this.fluid.updates,
      ...this.coupling?.metrics(),
    }
  }
}
function rFor(uid, seed, t) {
  return new Random(uid ^ seed ^ Math.imul(t, 327373)).next()
}
