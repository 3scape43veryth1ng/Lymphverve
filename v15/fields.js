// The on-disk map contains derived dimensionless fields. The optional study bundle
// adds the observed expression vectors separately. No GC annotation enters dynamics.
import { s } from '../v14/model.js'
const size = s.xy.length
const vector = () => new Float64Array(size)
const clamp = (x) => Math.max(0, Math.min(1, x))
export function develop(spots) {
  const degree = vector()
  for (const [i, j] of s.edges) {
    degree[i]++
    degree[j]++
  }
  function read(keys) {
    const cols = keys
      .split(' ')
      .map((t) => spots.genes.indexOf(t))
      .filter((i) => i >= 0)
    if (!cols.length) throw Error('No markers for ' + keys)
    const a = spots.raw.map(
      (r, i) =>
        cols.reduce((m, g) => m + Math.log1p((r[g] * 10000) / spots.library[i]), 0) / cols.length,
    )
    const y = a.slice()
    for (const [i, j] of s.edges) {
      y[i] += 0.5 * a[j]
      y[j] += 0.5 * a[i]
    }
    for (let i = 0; i < size; i++) y[i] /= 1 + 0.5 * degree[i]
    const top = y.slice().sort((u, v) => u - v)[Math.floor(0.99 * size)] || Math.max(...y) || 1
    return y.map((x) => clamp(x / top))
  }
  const sets = [
    'CXCL13',
    'CCL19',
    'CCL21',
    'CXCL12',
    'TNFSF13B',
    'IL7',
    'ACKR1 CHST4 ICAM1 PECAM1',
    'LYVE1 PDPN PROX1',
    'COL1A1 COL3A1 DCN LUM',
    'MS4A1 CD79A',
    'CD3D CD3E',
    'CD40LG ICOS',
    'LTB LTBR',
  ]
  const fields = sets.map((k) => read(k).map((x) => +x.toFixed(5)))
  return { fluid: spots.fluid, fields, sets }
}
export function advect(
  field,
  delta,
  flow,
  rate,
  source,
  decay,
  open = true,
  domain = s,
  bulk = 1,
  perfusion = 1,
) {
  const diffusion = (domain.diffusion ?? 0.024) / (bulk * bulk)
  if (!(rate >= 0 && rate <= 2)) throw Error('Invalid flow rate')
  rate = (rate * perfusion) / (bulk * bulk)
  // A changing length scale can require a smaller explicit timestep.
  const substeps = Math.max(
    1,
    Math.ceil(((flow.audit.maxCFL * Math.max(1, perfusion)) / (bulk * bulk) + decay) / 0.9),
  )
  let lost = 0
  for (let step = 0; step < substeps; step++) {
    for (let i = 0; i < size; i++) {
      const removed = open ? flow.loss[i] * rate * field[i] : 0
      lost += removed / substeps
      delta[i] = decay * ((source ? source[i] : 0) - field[i]) - removed
    }
    for (let e = 0; e < domain.edges.length; e++) {
      const [i, j] = domain.edges[e]
      const f =
        diffusion * (field[i] - field[j]) +
        rate * (flow.forward[e] * field[i] - flow.back[e] * field[j])
      delta[i] -= f
      delta[j] += f
    }
    for (let i = 0; i < size; i++) field[i] += delta[i] / substeps
  }
  return lost
}
export class Mesh {
  constructor(maps, rng, domain = s) {
    this.domain = domain
    this.rng = rng
    const [cx, c19, c21, c12, baff, il7, hev, lymph, collagen, B, T, help, lt] = maps.fields
    Object.assign(this, { hev, lymph, collagen, B, T, help, lt, fluid: maps.fluid })
    if (domain.volume)
      Object.assign(this, { fluid: domain.fluid, hev: domain.hev, lymph: domain.lymph })
    this.base = [cx, c19, c21, c12, baff, il7]
    this.displacement = Array.from({ length: 3 }, vector)
    this.force = Array.from({ length: 3 }, vector)
    this.strain = vector()
    this.weight = Float64Array.from(
      domain.edges,
      ([i, j]) => 0.18 + (0.82 * (collagen[i] + collagen[j] + c19[i] + c19[j])) / 4,
    )
    this.rest = this.weight.slice()
    this.enabled = Uint8Array.from(this.rest, (v) => Number(this.rng() < 0.65 + 0.33 * v))
    this.renewed = 0
    this.retired = 0
    this.inactive = this.enabled.reduce((a, b) => a + 1 - b, 0)
    this.connected = vector()
    this.released = this.base.map((a) => Float64Array.from(a))
    this.changes = 0
    this.lost = 0
    this.permissive = vector().fill(1)
    this.collagenSignal = vector()
    this.dynamic = true
  }
  update(density, bcount, tcount, ltLoad) {
    const domain = this.domain
    if (!this.dynamic) return
    const [x, y, z] = this.displacement,
      [rx, ry, rz] = this.force
    const { weight, rest, strain, collagen } = this
    strain.fill(0)
    this.connected.fill(0)
    for (let i = 0; i < size; i++) {
      rx[i] = -0.12 * x[i]
      ry[i] = -0.12 * y[i]
      rz[i] = -0.12 * z[i]
      this.collagenSignal[i] = Math.log1p(density[i])
    }
    let change = 0
    for (let e = 0; e < domain.edges.length; e++) {
      const [i, j] = domain.edges[e]
      const a = domain.xy[i],
        b = domain.xy[j]
      const dx = b[0] - a[0] + x[j] - x[i],
        dy = b[1] - a[1] + y[j] - y[i]
      const depth = domain.volume ? b[2] - a[2] : 0
      const dz = z[j] - z[i] + depth
      const L = Math.sqrt(dx * dx + dy * dy + dz * dz) || 1
      const length = domain.volume ? domain.pitch : Math.hypot(b[0] - a[0], b[1] - a[1])
      const extension = this.evolving
        ? (L * this.bulk) / (length * this.natural[e]) - 1
        : (L - length) / length
      if (this.evolving) this.natural[e] += 0.025 * ((L * this.bulk) / length - this.natural[e])
      // A remodeling event changes mechanical coupling, never hydraulic connectivity.
      const support = 0.5 * (this.lt[i] + this.lt[j])
      if (this.enabled[e]) {
        if (this.rng() < 0.001 * (1 - rest[e]) + Math.abs(extension) * 0.012) {
          this.enabled[e] = 0
          this.inactive++
          this.retired++
        }
      } else if (this.rng() < 0.002 * (rest[e] + support)) {
        this.enabled[e] = 1
        this.inactive--
        this.renewed++
      }
      if (!this.enabled[e]) continue
      this.connected[i] += weight[e]
      this.connected[j] += weight[e]
      strain[i] += Math.abs(extension) / 6
      strain[j] += Math.abs(extension) / 6
      const relax = weight[e] * extension * 0.22
      const pressure = (0.45 * (this.collagenSignal[i] - this.collagenSignal[j])) / length
      rx[i] += relax * dx + pressure * dx
      rx[j] += (-relax + pressure) * dx
      ry[i] += relax * dy + pressure * dy
      ry[j] += (-relax + pressure) * dy
      rz[i] += relax * dz
      rz[j] -= relax * dz
      if (domain.volume) {
        rz[i] += pressure * dz
        rz[j] += pressure * dz
      }
      // Relax strain on the mechanically active links.
      const target = clamp(
        (rest[e] * (1 + 0.25 * (this.lt[i] + this.lt[j]))) / (1 + 3 * Math.abs(extension)),
      )
      weight[e] += 0.045 * (target - weight[e])
      change += Math.abs(weight[e] - rest[e])
    }
    this.changes = change / domain.edges.length
    for (let i = 0; i < size; i++) {
      x[i] += rx[i] * 0.52
      y[i] += ry[i] * 0.52
      z[i] +=
        0.52 * (rz[i] + (domain.volume ? 0 : 0.6 * this.collagenSignal[i] * (1 - collagen[i])))
      this.permissive[i] =
        (0.86 + 0.14 * clamp(this.connected[i] / 3)) / (1 + 0.35 * collagen[i] + 2 * strain[i])
      if (this.evolving) continue
      const b = bcount[i] / (8 + bcount[i]),
        t = tcount[i] / (8 + tcount[i])
      const l = this.lt[i] * (1 + (ltLoad?.[i] ?? 0) / (4 + bcount[i] + tcount[i]))
      this.released[0][i] = (this.base[0][i] * (1 + 0.34 * l * b)) / (1 + strain[i])
      this.released[1][i] = (this.base[1][i] * (1 + 0.2 * t * l)) / (1 + strain[i])
      this.released[2][i] = this.base[2][i] / (1 + strain[i])
      this.released[4][i] = this.base[4][i] / (1 + 0.25 * b)
      this.released[5][i] = this.base[5][i] / (1 + 0.25 * t)
    }
  }
  transport(k, f, buffer, rate) {
    for (let step = 0; step < 2; step++) {
      const loss = advect(
        f,
        buffer,
        this.fluid,
        rate,
        this.released[k],
        k === 5 ? 0 : 0.018,
        true,
        this.domain,
        this.bulk,
        this.perfusion,
      )
      if (k === 5) this.lost += loss
    }
  }
}
