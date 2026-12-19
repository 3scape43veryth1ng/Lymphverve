// Units are µm, s, mPa. A deformable coordinate map defines the capsule.
export const H = 32,
  DT = 2,
  X = 21,
  Y = 27,
  Z = 17,
  M = X * Y * Z,
  shifts = [1, X, X * Y]
export const idx = (x, y, z) => x + X * (y + Y * z),
  origin = idx(10, 13, 8)
export const voxel = (x, y, z) => origin + idx(Math.round(x / H), Math.round(y / H), Math.round(z / H))
export const clamp = (x, a = 0, b = 1) => (x < a ? a : x > b ? b : x)
export function deform(u, v, w) {
  return [
    246 * u * (1 - 0.115 * v + 0.035 * Math.sin(6 * v)) -
      (71 + 64 * u) * Math.exp(-10 * v * v - 2 * w * w) +
      30 * v * v,
    350 * v,
    198 * w,
  ]
}
export function radius2(x, y, z) {
  const v = y / 350,
    w = z / 198,
    t = Math.exp(-10 * v * v - 2 * w * w),
    u = (x + 71 * t - 30 * v * v) / (246 * (1 - 0.115 * v + 0.035 * Math.sin(6 * v)) - 64 * t)
  return u * u + v * v + w * w
}
// Hydraulic compartments are derived from distance to the outer wall and
// lymphatic branches only. Afferent and efferent pressure reservoirs.
export const inlet = [deform(-1, 0, 0)]
export const outlet = deform(1, 0, 0)
export const zones = ['Parenchyma', 'Subcapsular sinus', 'Lymphatic sinus', 'Near HEV']
export const branches = [
  [-95, -182, 0],
  [-113, 152, 38],
  [23, -172, -67],
  [-55, 99, -93],
  [-76, -8, 96],
  [54, 162, 15],
  [27, 34, -102],
  [-158, -61, -30],
  [-103, 209, -17],
  [90, -177, 33],
  [-60, -193, 84],
  [-152, 67, 51],
]
export const drains = [
  [-32, 79, 13],
  [13, -98, -5],
  [5, 0, -85],
  [-37, -15, 83],
]
function distanceTo(p, q) {
  const x = q[0] - outlet[0],
    y = q[1],
    z = q[2],
    u = p[0] - outlet[0],
    t = clamp((u * x + p[1] * y + p[2] * z) / (x * x + y * y + z * z))
  return Math.hypot(u - t * x, p[1] - t * y, p[2] - t * z)
}
const arr = () => new Float64Array(M)
const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2])
export class Grid {
  constructor() {
    this.active = []
    this.pos = []
    this.mask = new Uint8Array(M)
    this.port = new Int8Array(M)
    this.region = new Uint8Array(M)
    this.blood = arr()
    this.hev = []
    this.exit = arr()
    this.edges = []
    this.i = []
    this.j = []
    this.axes = []
    for (let z = 1; z < Z - 1; z++)
      for (let y = 1; y < Y - 1; y++)
        for (let x = 1; x < X - 1; x++) {
          const p = [(x - 10) * H, (y - 13) * H, (z - 8) * H],
            i = idx(x, y, z)
          if (radius2(...p) > 1) continue
          this.active.push(i)
          this.mask[i] = 1
          this.pos[i] = p
          const shell = radius2(...p) > 0.753,
            lymph = drains.some((q) => distanceTo(p, q) < 27)
          const venule = branches.some((q) => dist(p, q) < 40)
          this.region[i] = shell ? 1 : lymph ? 2 : venule ? 3 : 0
          this.exit[i] = lymph ? 1 : 0
          if (venule && !shell && !lymph) this.hev.push(i)
          if (!shell && branches.some((q) => distanceTo(p, q) < 21)) this.blood[i] = 1
          if (dist(p, outlet) < 57) this.port[i] = -1
          else if (inlet.some((q) => dist(p, q) < 43)) this.port[i] = 1
        }
    const map = new Int32Array(M * 3).fill(-1)
    for (const i of this.active)
      shifts.forEach((d, a) => {
        if (this.mask[i + d]) {
          map[i * 3 + a] = this.i.length
          this.i.push(i)
          this.j.push(i + d)
          this.axes.push(a)
        }
      })
    this.L = this.i.length
    this.neigh = Int32Array.from(
      this.i.flatMap((i, e) =>
        shifts.flatMap((d) => [map[(i + d) * 3 + this.axes[e]], map[(i - d) * 3 + this.axes[e]]]),
      ),
    )
    this.free = this.active.filter((i) => !this.port[i])
    // Extend interpolated fields at the curved wall by the nearest interior voxel.
    this.near = Int32Array.from({ length: M }, (_, i) => (this.mask[i] ? i : -1))
    for (let n = 0; n < 4; n++)
      for (let i = 0; i < M; i++)
        if (this.near[i] < 0) {
          for (const d of shifts) {
            const j = this.near[i + d] >= 0 ? i + d : i - d
            if (this.near[j] >= 0) {
              this.near[i] = this.near[j]
              break
            }
          }
        }
  }
  at(x, y, z) {
    return this.near[voxel(x, y, z)]
  }
  sample(f, x, y, z) {
    x = x / H + 10
    y = y / H + 13
    z = z / H + 8
    const i = idx(x | 0, y | 0, z | 0),
      a = x % 1,
      b = y % 1,
      c = z % 1,
      m = this.near,
      j = i + X * Y
    return (
      (1 - c) *
        ((1 - b) * ((1 - a) * f[m[i]] + a * f[m[i + 1]]) +
          b * ((1 - a) * f[m[i + X]] + a * f[m[i + X + 1]])) +
      c *
        ((1 - b) * ((1 - a) * f[m[j]] + a * f[m[j + 1]]) +
          b * ((1 - a) * f[m[j + X]] + a * f[m[j + X + 1]]))
    )
  }
}
// Steady staggered Stokes–Brinkman (viscous Laplacian + porous drag).
// Split off the off-diagonal face Laplacian. For each sweep solve the
// variable-coefficient pressure equation by Jacobi-preconditioned CG.
export function flow(g, k = 8, dp = 15, mu = 1, permeabilityScale = null, options = {}) {
  const H = options.spacing ?? 32
  const { i: I, j: J, L, axes, neigh, port, free } = g,
    P = arr(),
    diag = arr(),
    B = arr(),
    r = arr(),
    d = arr(),
    ad = arr(),
    u = new Float64Array(L),
    C = u.slice(),
    R = u.slice()
  const perm = (i) => k * [1, 16, 8, 1][g.region[i]] * (permeabilityScale ? permeabilityScale[i] : 1)
  // Linear filtration into blood. The effective venous reference is the
  // efferent pressure. This is a reduced Starling term, with no reverse flow.
  const sink = arr()
  for (const i of free) diag[i] = sink[i] = g.blood[i] * (options.exchange ?? 0.023)
  for (const i of g.active) P[i] = port[i] === 1 ? 1 : 0
  for (let e = 0; e < L; e++) {
    const i = I[e],
      j = J[e]
    C[e] = 1 / (H * (0.5 / perm(i) + 0.5 / perm(j) + 6 / (H * H)))
    diag[i] += C[e]
    diag[j] += C[e]
  }
  function apply(x, y) {
    y.fill(0)
    for (const i of free) y[i] = sink[i] * x[i]
    for (let e = 0; e < L; e++) {
      const i = I[e],
        j = J[e],
        f = C[e] * (x[i] - x[j])
      y[i] += f
      y[j] -= f
    }
  }
  let residual = 1
  for (let it = 0; it < 20 && residual > 1e-6; it++) {
    B.fill(0)
    for (let e = 0; e < L; e++) {
      let v = 0
      for (let l = e * 6; l < e * 6 + 6; l++) if (neigh[l] >= 0) v += u[neigh[l]]
      R[e] = (C[e] * v) / H
      B[I[e]] -= R[e]
      B[J[e]] += R[e]
    }
    apply(P, ad)
    let rr = 0
    for (const i of free) {
      r[i] = B[i] - ad[i]
      d[i] = r[i] / diag[i]
      rr += d[i] * r[i]
    }
    for (let l = 0; l < 200 && rr > 1e-18; l++) {
      apply(d, ad)
      let s = 0,
        q = 0
      for (const i of free) s += d[i] * ad[i]
      const alpha = rr / s
      for (const i of free) {
        P[i] += alpha * d[i]
        r[i] -= alpha * ad[i]
        q += (r[i] * r[i]) / diag[i]
      }
      for (const i of free) d[i] = r[i] / diag[i] + (q / rr) * d[i]
      rr = q
    }
    residual = 0
    for (let e = 0; e < L; e++) {
      const v = C[e] * (P[I[e]] - P[J[e]]) + R[e]
      residual = Math.max(residual, Math.abs(v - u[e]))
      u[e] = v
    }
  }
  const base = P.slice(),
    ref = u.slice(),
    v = [arr(), arr(), arr()],
    net = arr(),
    speed = arr()
  const self = {
    v,
    P,
    u,
    speed,
    net,
    residual,
    k,
    scale(dp, mu) {
      let max = 0,
        influx = 0,
        err = 0,
        outflux = 0,
        absorbed = 0
      for (const f of v) f.fill(0)
      net.fill(0)
      for (let e = 0; e < L; e++) {
        const i = I[e],
          j = J[e],
          a = axes[e],
          w = (u[e] = (ref[e] * dp) / mu)
        v[a][i] += w * 0.5
        v[a][j] += w * 0.5
        net[i] += w
        net[j] -= w
      }
      for (const i of g.active) {
        P[i] = base[i] * dp
        speed[i] = Math.hypot(v[0][i], v[1][i], v[2][i])
        max = Math.max(max, speed[i])
        if (port[i] === 1) influx += net[i] * H * H
        else if (port[i] === -1) outflux -= net[i] * H * H
        else {
          const q = (sink[i] * P[i]) / mu
          absorbed += q * H * H
          err = Math.max(err, Math.abs(net[i] + q) / H)
        }
      }
      Object.assign(self, { max, influx, outflux, absorbed, err })
    },
  }
  self.scale(dp, mu)
  return self
}
// Conservative interior face flux. Clean inflow, convective outflow through port cells.
export function transport(g, hyd, c, dc, D, dt, H = 32) {
  const { i: I, j: J, L } = g,
    a = dt / H,
    b = D / H,
    { u, net } = hyd
  dc.fill(0)
  for (let e = 0; e < L; e++) {
    const i = I[e],
      j = J[e],
      v = u[e],
      f = a * (v * (v > 0 ? c[i] : c[j]) + b * (c[i] - c[j]))
    dc[i] -= f
    dc[j] += f
  }
  for (const i of g.active) c[i] += dc[i] + (net[i] < 0 ? a * c[i] * net[i] : 0)
}
