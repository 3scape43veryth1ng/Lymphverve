// Human-scale reference geometry, in micrometers. The surface and voxel generator
// share an analytic inverse, so a rotated view never changes physical membership.
import solid from './volume.json' with { type: 'json' }
import { random } from '../v14/model.js'
export { solid }
const [A, B, C] = solid.axes
const H = solid.pitch
export function surface(u, v, w) {
  const q = Math.exp(-10 * v * v - 2 * w * w)
  return [
    (A * (1 - 0.1 * v + 0.034 * Math.sin(6 * v)) - 740 * q) * u - 815 * q + 360 * v * v,
    B * v,
    C * w,
  ]
}
export function radius2(x, y, z) {
  const v = y / B,
    w = z / C,
    q = Math.exp(-10 * v * v - 2 * w * w)
  const u = (x + 815 * q - 360 * v * v) / (A * (1 - 0.1 * v + 0.034 * Math.sin(6 * v)) - 740 * q)
  return u * u + v * v + w * w
}
const sites = solid.xy.length
const key = (x, y, z) => Math.round(x / H) + 32 * Math.round(y / H) + 2048 * Math.round(z / H)
const index = new Map(solid.xy.map((p, i) => [key(...p), i]))
export const adjacent = Array.from({ length: sites }, () => [])
for (const [i, j] of solid.edges) {
  adjacent[i].push(j)
  adjacent[j].push(i)
}
export const voxel = (x, y, z) => index.get(key(x, y, z))
export function place(m, h, i, rng) {
  const p = solid.xy[i],
    a = 3 * h
  for (let j = 0; j < 12; j++) {
    const x = p[0] + H * (rng() - 0.5) * 0.985,
      y = p[1] + H * (rng() - 0.5) * 0.985,
      z = p[2] + H * (rng() - 0.5) * 0.985
    if (radius2(x, y, z) > 0.95 ** 2) continue
    m.xy[a] = x
    m.xy[a + 1] = y
    m.xy[a + 2] = z
    return
  }
  m.xy.set(p, a)
}
export function assemble(m) {
  const rng = random(m.seed ^ 0x3947)
  for (let h = 0; h < m.rows.length; h++) place(m, h, m.spot[h], rng)
  m.origin.set(m.xy)
  for (const g of [...m.gradient, m.repulsion]) g.push(new Float64Array(sites))
}
function gradient(field, components, weight) {
  const [u, v, w] = components
  u.fill(0)
  v.fill(0)
  w.fill(0)
  if (!weight) return
  for (const [i, j] of solid.edges) {
    const a = solid.xy[i],
      b = solid.xy[j]
    const d = (weight * (field[j] - field[i])) / (2 * H)
    const dx = d * (b[0] - a[0]),
      dy = d * (b[1] - a[1]),
      dz = d * (b[2] - a[2])
    u[i] += dx
    u[j] += dx
    v[i] += dy
    v[j] += dy
    w[i] += dz
    w[j] += dz
  }
}
export function moveVolume(m) {
  const { xy, v, spot, rng, mesh, bias } = m
  for (let k = 0; k < 6; k++) {
    const f = k === 5 ? m.tracer : m.fields[k]
    mesh.transport(k, f, m.delta, m.rate)
    if (k < 4) gradient(f, m.gradient[k], 1 / m.scale)
  }
  for (let i = 0; i < sites; i++) m.stress[i] = Math.log1p(m.density[i] / m.volumeRatio)
  gradient(m.stress, m.repulsion, -m.crowding)
  const phys = m.physiology
  if (phys && m.minute % 5 === 0) gradient(m.traffic.tissue, phys.gradient, 1 / m.scale)
  for (let h = 0; h < m.rows.length; h++) {
    if (!m.alive[h]) continue
    const i = spot[h],
      a = 3 * h
    let speed = (m.speed[m.type[h]] * m.mobility[h] * mesh.permissive[i]) / m.scale
    if (!speed) continue
    let x = 0,
      y = 0,
      z = 0
    for (let k = 0; k < 4; k++) {
      const sensitivity = bias[4 * h + k] * m.weights[k],
        g = m.gradient[k]
      x += sensitivity * g[0][i]
      y += sensitivity * g[1][i]
      z += sensitivity * g[2][i]
    }
    if (phys) {
      const state = m.profile(h)?.state ?? m.data.states[m.type[h]]
      if (state === 'GC' || state === 'Tfh') {
        speed *= phys.motility(m, i, state, h)
        const r = 4 * phys.restraint(m, i, state, h)
        x -= r * phys.gradient[0][i]
        y -= r * phys.gradient[1][i]
        z -= r * phys.gradient[2][i]
      }
    }
    const f = (3 * m.taxis) / (1 + 4 * Math.sqrt(x * x + y * y + z * z))
    const vx = (v[a] = 0.48 * v[a] + (rng() - 0.5) * 1.65 + f * x + m.repulsion[0][i])
    const vy = (v[a + 1] = 0.48 * v[a + 1] + (rng() - 0.5) * 1.65 + f * y + m.repulsion[1][i])
    const vz = (v[a + 2] = 0.48 * v[a + 2] + (rng() - 0.5) * 1.65 + f * z + m.repulsion[2][i])
    const scale = speed / Math.max(0.75, Math.sqrt(vx * vx + vy * vy + vz * vz))
    const X = xy[a] + vx * scale,
      Y = xy[a + 1] + vy * scale,
      Z = xy[a + 2] + vz * scale
    const next = voxel(X, Y, Z)
    if (next === undefined || radius2(X, Y, Z) > 0.95 ** 2) {
      v[a] *= -1
      v[a + 1] *= -1
      v[a + 2] *= -1
      continue
    }
    if (next !== i) {
      m.density[i]--
      m.density[next]++
      m.hops++
      spot[h] = next
    }
    xy[a] = X
    xy[a + 1] = Y
    xy[a + 2] = Z
  }
  m.minute++
}
export function compartment(i, domain = solid) {
  if (solid.inlet[i] > 0) return 'Afferent inlet'
  if (solid.radius[i] > solid.boundary - 0.095) return 'Subcapsular rim'
  if (domain.sinusDistance[i] < H * 0.71) return 'Lymphatic sinus'
  if (solid.hevDistance[i] < H * 0.71) return 'HEV vicinity'
  return 'Parenchyma'
}
