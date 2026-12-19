import { grid8 as g, M, clamp, deform } from '../organ/anatomy.js'
import { numeric } from './registry.js'
import { parseText } from '../atlas/data.js'
import { field } from './transport.js'

// Project one PBS section to the material midplane by its principal axes.
// Only non-lymphocyte covariates enter the fit; the z extent is not observed.
export function population(text) {
  const { header, rows } = parseText(text)
  const read = (row, k) => Number(row[header.indexOf(k)])
  const xs = rows.map((r) => read(r, 'x')),
    ys = rows.map((r) => read(r, 'y'))
  const avg = (a) => a.reduce((x, y) => x + y, 0) / a.length
  const mx = avg(xs),
    my = avg(ys)
  let xx = 0,
    xy = 0,
    yy = 0
  for (const row of rows) {
    const x = read(row, 'x') - mx,
      y = read(row, 'y') - my
    xx += x * x
    xy += x * y
    yy += y * y
  }
  const theta = 0.5 * Math.atan2(2 * xy, xx - yy),
    c = Math.cos(theta),
    s = Math.sin(theta)
  const ax = xs.map((x, i) => c * (x - mx) + s * (ys[i] - my))
  const bx = xs.map((x, i) => -s * (x - mx) + c * (ys[i] - my))
  const long = Math.max(...ax.map(Math.abs)),
    short = Math.max(...bx.map(Math.abs))
  const genes = { Cxcl13: 'CXCL13', Ccl19: 'CCL19', Ccl21a: 'CCL21' }
  const spots = rows.map((r, j) => {
    const a = bx[j] / short,
      b = ax[j] / long,
      n = Math.max(1, Math.hypot(a, b))
    const xyz = deform((0.96 * a) / n, (0.96 * b) / n, 0).map((x) => x * 0.36)
    const signals = {}
    for (const [gene, k] of Object.entries(genes)) {
      const v = read(r, gene)
      if (v > 0) signals[k] = (v * 10000) / read(r, 'total')
    }
    return { xyz, signals }
  })
  return {
    kind: 'population',
    name: 'GSE173778 · PBS Visium',
    unit: 'um',
    length: 252,
    spots,
    sigma: 10,
  }
}
export function condition(data) {
  if (
    !data ||
    !['population', 'individual'].includes(data.kind) ||
    data.unit !== 'um' ||
    !Array.isArray(data.spots) ||
    !data.spots.length
  )
    throw Error('Spatial input requires registered µm coordinates')
  if (data.kind === 'individual' && (!data.animal || !data.registration || !data.site))
    throw Error('Individual needs animal, site, registration')
  const sigma = numeric(data.sigma, 1, 500),
    sc = numeric(data.length, 1, 2000) / 700
  const label =
    data.kind === 'individual' ? 'Individual · registered section' : 'Population · PBS section'
  const strength = numeric(data.strength ?? 0.35, 0, 1)
  const grids = new Map()
  for (const row of data.spots) {
    if (!Array.isArray(row.xyz) || row.xyz.length !== 3)
      throw Error('Coordinates must have three components')
    row.xyz.forEach((x) => numeric(x, -data.length, data.length))
    for (const [key, x] of Object.entries(row.signals || {})) {
      numeric(x, 0, 1e8)
      if (x === 0) continue // an RNA non-detection is not a measured absence
      if (!grids.has(key)) grids.set(key, { sum: 0, n: 0, points: [] })
      const d = grids.get(key)
      d.sum += x
      d.n++
      d.points.push([...row.xyz, x])
    }
  }
  let factors = []
  return {
    label,
    init(net, sim) {
      if (sim.cfg.length !== data.length)
        throw Error('The registered section and model lengths must agree.')
      for (const [key, d] of grids) {
        const m = net.f.map.get(key)
        if (!m && key !== 'permeability') throw Error('Unregistered spatial covariate: ' + key)
        const factor = field().fill(1)
        for (const i of g.active) {
          const [x, y, z] = g.pos[i]
          let total = 0,
            w = 0
          for (const [X, Y, Z, v] of d.points) {
            const q = ((x * sc - X) ** 2 + (y * sc - Y) ** 2 + (z * sc - Z) ** 2) / (sigma * sigma)
            if (q > 9) continue
            const weight = Math.exp(-0.5 * q)
            total += weight * v
            w += weight
          }
          if (w > 0)
            factor[i] +=
              strength * Math.min(1, w) * (clamp(((total / w) * d.n) / d.sum, 0.1, 3) - 1)
        }
        if (m) factors.push([m, factor])
        else net.f.wall.set(factor)
      }
      if (!grids.size) throw Error('No nonzero covariates')
    },
    release() {
      for (const [m, k] of factors) for (const i of g.active) m.q[i] *= k[i]
    },
  }
}
