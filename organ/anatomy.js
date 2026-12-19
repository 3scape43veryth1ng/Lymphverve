// Reference coordinates in µm for a 700 µm node, physically rescaled in hydraulics and mechanics.
import { Grid, radius2, deform, H, M, clamp, outlet } from '../mouse/flow.js'
export const kinds = ['T', 'B', 'DC', 'Mac', 'FRC']
export const titles = ['Naïve T cells', 'Naïve B cells', 'Dendritic cells', 'Macrophages', 'Stromal cells']
export const colors8 = ['#42e8dd', '#b39aff', '#ffc462', '#ff7c93', '#9bdd83']
export const inner = 0.896
const mix = (a, b, v) => a.map((x, i) => x * (1 - v) + b[i] * v)
function tube(kind, points, r) {
  const p = [points[0]]
  for (let i = 0; i < points.length - 1; i++) {
    const a = points[Math.max(0, i - 1)],
      b = points[i],
      c = points[i + 1],
      d = points[Math.min(i + 2, points.length - 1)]
    for (let j = 1; j <= 9; j++) {
      const v = j / 9
      p.push(
        b.map(
          (x, k) =>
            x +
            0.5 *
              v *
              (c[k] -
                a[k] +
                v * (2 * a[k] - 5 * x + 4 * c[k] - d[k] + v * (3 * x - 3 * c[k] + d[k] - a[k]))),
        ),
      )
    }
  }
  return { kind, p, r }
}
export function vessels() {
  const v = [],
    add = (k, p, r) => v.push(tube(k, p, r))
  const gate = deform(-1, 0, 0)
  add('in', [[-420, -70, 38], [-370, -60, 20], [-328, -10, 0], gate, deform(-0.955, 0, 0)], 24.5)
  add('out', [deform(0.9, 0, 0), outlet, [191, 12, -6], [290, 70, -12], [413, 72, -5]], 35)
  const art = [-3, -33, 20],
    ven = [-12, 32, -14]
  add('artery', [[383, -89, 25], [285, -80, 18], [183, -36, 22], art], 12)
  add('vein', [ven, [160, 38, -18], [254, 109, -19], [350, 140, -26]], 15)
  for (const side of [-1, 1]) {
    const hub = [-38, side * 110, side * 18]
    const va = [hub[0] + 20, hub[1], hub[2] - 25],
      aa = [hub[0] - 12, hub[1] - side * 15, hub[2] + 26]
    add('artery', [art, [-26, side * 58, 34], aa], 7.2)
    add('vein', [ven, [0, side * 58, -27], va], 9)
    for (let j = 0; j < 6; j++) {
      const u = [-0.64, -0.08, 0.38, -0.55, 0.11, 0.54][j]
      const t = [0.38, 0.76, 0.59, 0.43, 0.36, 0.32][j]
      const w = [0.03, -0.1, 0.26, -0.38, -0.64, -0.24][j] * side
      const end = deform(u, side * t, w)
      const neck = mix(end, va, 0.18)
      const elbow = mix(va, end, 0.44)
      elbow[2] += j % 2 ? 20 : -16
      add('vein', [va, elbow, neck], 4.8)
      add('hev', [neck, mix(neck, end, 0.55).map((x, i) => x + (i === 2 ? 7 : 0)), end], 9)
      const tip = end.map((x, i) => x + [12, -side * 13, 9][i])
      add('artery', [aa, mix(aa, tip, 0.57).map((x, i) => x + (i === 2 ? 17 : 0)), tip], 3.6)
      add('capillary', [tip, [end[0] + 15, end[1] + side * 2, end[2] - 5], end], 2.5)
    }
    const a = deform(0.4, 0.23 * side, -0.23 * side)
    add('sinus', [deform(0.92, 0, 0), deform(0.67, side * 0.1, -0.1 * side), a], 22)
    for (let z of [-1, 1]) {
      const q = deform(-0.15, 0.51 * side, 0.37 * z)
      add('sinus', [a, deform(0.06, 0.31 * side, z * 0.19), q], 13)
      add('sinus', [q, deform(-0.42, 0.58 * side, 0.29 * z), deform(-0.54, 0.71 * side, 0.3 * z)], 8)
    }
  }
  return v
}
const norm2 = (a, b) => (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
export function distance(p, line) {
  let best = Infinity
  for (let j = 1; j < line.length; j++) {
    const a = line[j - 1],
      b = line[j]
    const x = b[0] - a[0],
      y = b[1] - a[1],
      z = b[2] - a[2]
    const u = p[0] - a[0],
      v = p[1] - a[1],
      w = p[2] - a[2]
    const t = clamp((x * u + y * v + z * w) / (x * x + y * y + z * z || 1))
    best = Math.min(best, (u - t * x) ** 2 + (v - t * y) ** 2 + (w - t * z) ** 2)
  }
  return Math.sqrt(best)
}
export class OrganGrid extends Grid {
  constructor() {
    super()
    this.lines = vessels()
    this.hev = []
    this.blood.fill(0)
    this.exit.fill(0)
    this.port.fill(0)
    this.open = []
    this.scs = []
    this.med = []
    this.peri = []
    this.inlets = []
    this.outlets = []
    this.hevDist = new Float64Array(M).fill(1e6)
    this.sDist = new Float64Array(M).fill(1e6)
    this.bDist = new Float64Array(M).fill(1e6)
    this.frac = new Float64Array(M)
    this.barriers = []
    // Segment sets include all possible intraluminal points of the assigned voxel.
    for (const i of this.active) {
      const p = this.pos[i],
        r = Math.sqrt(radius2(...p))
      const near = (this.barriers[i] = [])
      let b = 1e6,
        s = 1e6,
        h = 1e6
      for (const line of this.lines) {
        if (line.kind === 'in' || line.kind === 'out') continue
        const L = line.p,
          dist = distance(p, L) - line.r
        if (line.kind === 'sinus') {
          s = Math.min(s, dist)
          continue
        }
        if (line.kind === 'hev') h = Math.min(h, dist)
        b = Math.min(b, dist)
        if (dist < 50) {
          for (let j = 1; j < L.length; j++) {
            const a = L[j - 1],
              t = L[j],
              x = t[0] - a[0],
              y = t[1] - a[1],
              z = t[2] - a[2],
              d2 = x * x + y * y + z * z
            if (norm2(a, p) > (50 + Math.sqrt(d2) + line.r) ** 2) continue
            near.push([a[0], a[1], a[2], x, y, z, 1 / (d2 || 1), line.r])
          }
        }
      }
      this.bDist[i] = b
      this.sDist[i] = s
      this.hevDist[i] = h
      const scs = r >= inner,
        lymph = s <= 9,
        portal = h < 27 && !scs && !lymph
      this.region[i] = scs ? 1 : lymph ? 2 : portal ? 3 : 0
      if (scs) this.scs.push(i)
      if (lymph) {
        this.med.push(i)
        this.exit[i] = 1
      }
      if (portal) this.hev.push(i)
      if (!scs && b < 18) {
        this.blood[i] = clamp((18 - b) / 18)
        this.peri.push(i)
      }
      if (norm2(p, deform(-1, 0, 0)) < 36 ** 2) {
        this.port[i] = 1
        this.inlets.push(i)
      }
      if (norm2(p, outlet) < 41 ** 2) {
        this.port[i] = -1
        this.outlets.push(i)
      }
      if (this.port[i]) this.blood[i] = 0
      if (!scs && !lymph) this.open.push(i)
    }
    this.free = this.active.filter((i) => !this.port[i])
    this.entry = this.lines.filter((l) => l.kind === 'hev')
  }
  insideVessel(x, y, z, i, margin = 0) {
    const seg = this.barriers[i]
    if (!seg || this.bDist[i] > 32 + margin) return false
    for (let j = 0; j < seg.length; j++) {
      const v = seg[j],
        dx = x - v[0],
        dy = y - v[1],
        dz = z - v[2]
      const t = clamp((dx * v[3] + dy * v[4] + dz * v[5]) * v[6])
      if ((dx - v[3] * t) ** 2 + (dy - v[4] * t) ** 2 + (dz - v[5] * t) ** 2 < (v[7] + margin) ** 2)
        return true
    }
    return false
  }
}
export const grid8 = new OrganGrid()
export const distance3 = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z)
export { deform, radius2, clamp, H, M }
