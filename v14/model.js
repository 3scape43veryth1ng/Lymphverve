// A human section and a population of dissociated cells from separate studies.
// Spatial abundance is a prior for the initial draw only. Region labels are readouts.
import atlas from './atlas.json' with { type: 'json' }
export const { cells, section: s, states } = atlas
export const groups = [
  'B',
  'CD4',
  'CD8',
  'T',
  'Treg',
  'Plasma',
  'NK',
  'Myeloid',
  'DC',
  'Stroma',
  'Endothelium',
  'Other',
]
export const colors = [
  '#a88aff',
  '#27e0d2',
  '#53b8ff',
  '#65ead4',
  '#8ddaea',
  '#ff8290',
  '#f6b85e',
  '#ff8268',
  '#ffe697',
  '#b6e879',
  '#6690ff',
  '#b6c3d7',
]
export const channels = ['CXCL13', 'CCL19', 'CCL21', 'CXCL12', 'BAFF']
const n = s.xy.length,
  zeros = () => new Float64Array(n)
const neighbors = Array.from({ length: n }, () => [])
for (const [i, j] of s.edges) {
  neighbors[i].push(j)
  neighbors[j].push(i)
}
export function random(seed) {
  let a = seed | 0
  return () => {
    a = (a + 0x6d2b79f5) | 0
    let t = Math.imul(a ^ (a >>> 15), 1 | a)
    t ^= t + Math.imul(t ^ (t >>> 7), 61 | t)
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296
  }
}
function ratio(a) {
  const k = Math.max(...a) || 1
  return a.map((x) => x / k)
}
export const summed = s.abundance.map((a) => a.reduce((r, v) => r + v, 0))
export const fraction = (re) =>
  s.abundance.map((a, i) => a.reduce((r, v, j) => r + (re.test(s.types[j]) ? v : 0), 0) / summed[i])
export const observed = {
  B: fraction(/^B_/),
  T: fraction(/^T_/),
  GC: fraction(/^B_GC/),
  Endo: fraction(/^Endo$/),
}
const lineage = {
  B: /^B_(?!plasma)/,
  CD4: /^T_CD4/,
  CD8: /^T_CD8/,
  T: /^T_/,
  Treg: /^T_Treg/,
  Plasma: /^B_plasma/,
  DC: /^DC_/,
  Myeloid: /^(Macrophages|Monocytes)/,
  NK: /^(NK|ILC)/,
  Endothelium: /^Endo$/,
  Stroma: /^(FDC|VSMC)/,
  Other: /^$/,
}
function match(label, group, state) {
  const t = label.toLowerCase()
  if (group === 'B' && state === 'GC') return /^B_GC/
  if (group === 'B' && state === 'Memory') return /^B_mem/
  if (group === 'CD4' && state === 'Tfh') return /TfH/
  if (state === 'Naive' && ['B', 'CD4', 'CD8', 'T'].includes(group))
    return new RegExp({ B: '^B_', CD4: '^T_CD4', CD8: '^T_CD8', T: '^T_' }[group] + '.*naive$')
  if (state === 'Memory' && group === 'CD4') return /^T_CD4\+$/
  if (state === 'Memory' && group === 'CD8') return /^T_CD8.*(CD161|cytotoxic)/
  if (t.includes('follicular dendritic')) return /^FDC$/
  if (t.includes('plasmacytoid')) return /pDC/
  if (t.includes('cd141')) return /cDC1/
  if (t.includes('cd1c')) return /cDC2/
  if (t.includes('mast cell')) return /^Mast$/
  if (t.includes('monocyte')) return /Monocytes/
  if (t.includes('macrophage')) return /^Macrophages/
  if (t.includes('innate lymphoid')) return /^ILC$/
  if (t.includes('nk t')) return /^NKT$/
  if (group === 'NK') return /^NK$/
  return lineage[group]
}
function prior(label, group, state, mixed, spatialType) {
  const re = match(label, group, state)
  const indices = s.types
    .map((t, i) => ((spatialType ? t === spatialType : re.test(t)) ? i : -1))
    .filter((j) => j >= 0)
  let total = 0
  const cdf = s.abundance.map(
    (a) => (total += mixed || !indices.length ? 1 : indices.reduce((sum, j) => sum + a[j], 0)),
  )
  function sample(r) {
    let lo = 0,
      hi = n - 1,
      target = r() * total
    while (lo < hi) {
      const mid = (lo + hi) >> 1
      if (cdf[mid] <= target) lo = mid + 1
      else hi = mid
    }
    return lo
  }
  const sensitivities = Object.values(s.axes)
    .slice(0, 5)
    .map((axis, k) => {
      const ref = k === 2 ? s.axes['CCL19^CCR7'].receiver : axis.receiver
      const vals = indices.map((j) => ref[s.types[j]]).filter(Number.isFinite)
      return vals.length
        ? vals.reduce((x, y) => x + y, 0) / vals.length / Math.max(...Object.values(ref))
        : 0
    })
  return { sample, sensitivities, indices }
}
const localPt = {}
for (const [group, p] of Object.entries(states)) {
  const js = p.profiles.index.map((t) => s.types.indexOf(t))
  localPt[group] = s.abundance.map(
    (a) => js.reduce((v, j, m) => v + a[j] * p.pt[m], 0) / (js.reduce((v, j) => v + a[j], 0) || 1),
  )
}
export function stateScore(group, state, i) {
  const profile = states[group]
  if (!profile) return null
  if (state === 'Naive') return 0
  if (group === 'B' && state === 'Memory')
    return profile.pt[profile.profiles.index.indexOf('B_mem')]
  return localPt[group][i]
}
export function contextProfile(group, state, i) {
  const p = states[group]
  if (!p) return null
  let weights = p.profiles.index.map((t) => s.abundance[i][s.types.indexOf(t)])
  if (state === 'Naive') weights = p.profiles.index.map((t) => Number(t.endsWith('naive')))
  if (state === 'Memory' && group === 'B')
    weights = p.profiles.index.map((t) => Number(t === 'B_mem'))
  const sum = weights.reduce((x, y) => x + y, 0)
  if (!sum) return null
  return {
    genes: p.genes,
    values: p.genes.map(
      (_, g) => weights.reduce((x, w, j) => x + w * p.profiles.data[j][g], 0) / sum,
    ),
  }
}
function pressure() {
  // Dimensionless Darcy potential on an equal-area 2-D graph. Robin exchange
  // with a unit-pressure perimeter reservoir and a low-pressure Endo sink.
  const p = zeros(),
    input = zeros(),
    sink = zeros(),
    endo = ratio(observed.Endo)
  for (let i = 0; i < n; i++) {
    input[i] = neighbors[i].length < 6 ? 0.34 : 0
    sink[i] = 0.012 + 0.24 * endo[i]
    p[i] = 0.3
  }
  let error = 1
  for (let it = 0; it < 1200 && error > 1e-9; it++) {
    error = 0
    for (let i = 0; i < n; i++) {
      let total = input[i]
      for (const j of neighbors[i]) total += p[j]
      const diff = total / (neighbors[i].length + input[i] + sink[i]) - p[i]
      p[i] += 1.5 * diff
      error = Math.max(error, Math.abs(diff))
    }
  }
  let incoming = 0,
    outgoing = 0
  for (let i = 0; i < n; i++) {
    incoming += input[i] * (1 - p[i])
    outgoing += p[i] * sink[i]
  }
  return { p, sink, incoming, outgoing, error }
}
export const flow = pressure()
const sources = Object.values(s.axes)
  .slice(0, 5)
  .map(({ sender }, k) => {
    const w = s.types.map((t) => sender[t] ?? 0)
    const src = ratio(s.abundance.map((a) => a.reduce((sum, x, j) => sum + x * w[j], 0)))
    if (k !== 1 && k !== 2) return src
    const marker = s.genes.indexOf(channels[k])
    const observed = ratio(s.clusters.map((c) => s.means[c][marker]))
    return src.map((v, i) => 0.4 * v + 0.6 * observed[i])
  })
// Symmetric exchange and conservative first-order upwind transport on the hex lattice.
// Each minute consists of two 30 s substeps. D = 12 µm²/s, nominal pitch = 100 µm.
export function transport(field, delta, rate = 1, source = null, decay = 0, absorb = true) {
  if (!(rate >= 0 && rate <= 2)) throw Error('Flow outside stable range')
  const p = flow.p
  for (let i = 0; i < n; i++)
    delta[i] =
      (source ? source[i] * decay : 0) -
      field[i] * (decay + (absorb ? 0.026 * rate * p[i] * flow.sink[i] : 0))
  for (const [i, j] of s.edges) {
    const adv = 0.026 * rate * (p[i] - p[j])
    const flux = 0.024 * (field[i] - field[j]) + adv * (adv > 0 ? field[i] : field[j])
    delta[i] -= flux
    delta[j] += flux
  }
  for (let i = 0; i < n; i++) field[i] += delta[i]
}
function check(ok, reason = 'Invalid human cell file. Use v14/import_human.py.') {
  if (!ok) throw Error(reason)
}
export function validate(d) {
  check(
    d?.format === 'Lymphverve-human-1' &&
      d.units === 'log1p CP10K' &&
      typeof d.collection === 'string' &&
      d.categories,
  )
  const keys = ['type', 'donor', 'site', 'method']
  for (const k of keys)
    check(
      Array.isArray(d.categories[k]) &&
        d.categories[k].every((t) => typeof t === 'string' && t.length < 500),
    )
  check(
    Array.isArray(d.types) &&
      d.types.length === d.categories.type.length &&
      d.types.every((t) => groups.includes(t)),
  )
  check(
    Array.isArray(d.states) &&
      d.states.length === d.types.length &&
      d.states.every((t) => typeof t === 'string'),
  )
  check(
    Array.isArray(d.genes) &&
      d.genes.length >= 8 &&
      new Set(d.genes).size === d.genes.length &&
      d.genes.every((t) => typeof t === 'string' && t.length < 60),
  )
  check(
    Array.isArray(d.rows) &&
      d.rows.length > 0 &&
      d.rows.length <= 300000 &&
      d.rows.length === d.expression?.length &&
      d.rows.length === d.pt?.length,
  )
  if (d.study)
    check(
      Array.isArray(d.datasets) &&
        d.datasets.every((x) => typeof x === 'string') &&
        Array.isArray(d.study) &&
        d.study.length === d.rows.length &&
        d.study.every((i) => Number.isInteger(i) && i >= 0 && i < d.datasets.length),
    )
  for (let i = 0; i < d.rows.length; i++) {
    const r = d.rows[i],
      e = d.expression[i],
      p = d.pt[i]
    check(
      Array.isArray(r) &&
        r.length === 7 &&
        r.every(Number.isSafeInteger) &&
        keys.every((k, j) => r[j] >= 0 && r[j] < d.categories[k].length),
    )
    check(
      Array.isArray(e) &&
        e.length === d.genes.length &&
        e.every((a) => a >= 0 && a <= 9.212 && Number.isFinite(a)),
    )
    check(p === null || (Number.isFinite(p) && p >= 0 && p <= 1))
  }
  if (d.direct) {
    const n = d.rows.length
    check(
      typeof d.sha256 === 'string' &&
        /^[0-9a-f]{64}$/.test(d.sha256) &&
        Number.isSafeInteger(d.total),
    )
    check(
      Array.isArray(d.sourceRows) &&
        d.sourceRows.length === n &&
        d.sourceRows.every((k) => Number.isSafeInteger(k) && k >= 0 && k < d.total) &&
        new Set(d.sourceRows).size === n,
      'Repeated or invalid H5AD row',
    )
    check(d.rows.every((r) => r[4] > 0 && r[5] > 0))
    check(
      Array.isArray(d.spatialTypes) &&
        d.spatialTypes.length === d.types.length &&
        d.spatialTypes.every((t) => t === null || s.types.includes(t)),
    )
    check(
      Array.isArray(d.uncertainty) &&
        d.uncertainty.length === n &&
        d.uncertainty.every(
          (v, i) => v === null || (d.pt[i] !== null && Number.isFinite(v) && v >= 0 && v <= 1),
        ),
    )
    const lineage = (i) => {
      const g = d.types[d.rows[i][0]]
      return g === 'Treg' ? 'CD4' : g === 'Plasma' ? 'B' : g
    }
    const allowed = ['B', 'CD4', 'CD8']
    if (d.stromalRoot) {
      const metadata = d.audit?.trajectory?.Stroma
      check(
        typeof d.stromalRoot === 'string' &&
          metadata?.rootLabel === d.stromalRoot &&
          typeof metadata.rootEvidence === 'string' &&
          metadata.rootEvidence.trim().length > 0,
      )
      const anchors = d.rows.filter(
        ([t], i) =>
          d.types[t] === 'Stroma' && d.categories.type[t] === d.stromalRoot && d.pt[i] === 0,
      )
      if (anchors.length >= 3) allowed.push('Stroma')
    }
    check(d.pt.every((v, i) => v === null || allowed.includes(lineage(i))))
    check(Array.isArray(d.links) && d.links.length <= 12 * n)
    for (const edge of d.links) {
      check(
        Array.isArray(edge) &&
          edge.length === 2 &&
          edge.every((i) => Number.isInteger(i) && i >= 0 && i < n && d.pt[i] !== null),
      )
      const [a, b] = edge
      check(a < b && lineage(a) === lineage(b), 'Invalid trajectory edge')
    }
  }
  return d
}
export class Human {
  constructor(
    data = cells,
    {
      donor = -1,
      site = -1,
      seed = 301,
      mixed = false,
      rate = 1,
      taxis = 1,
      crowding = 1,
      weights = [1, 1, 1, 1],
    } = {},
  ) {
    this.data = data
    this.seed = seed
    this.mixed = mixed
    this.rate = rate
    this.taxis = taxis
    this.crowding = crowding
    this.weights = weights
    this.priors = data.types.map((g, t) =>
      prior(data.categories.type[t], g, data.states[t], mixed, data.spatialTypes?.[t]),
    )
    this.groups = data.types.map((g) => groups.indexOf(g))
    const r = random(seed)
    this.rng = random(seed ^ 0x45d9f3b)
    this.rows = []
    this.counts = new Array(groups.length).fill(0)
    for (let i = 0; i < data.rows.length; i++) {
      const row = data.rows[i]
      if ((donor < 0 || row[1] === donor) && (site < 0 || row[2] === site)) {
        this.rows.push(i)
        this.counts[this.groups[row[0]]]++
      }
    }
    const m = this.rows.length
    check(m, 'No cells match the donor and site filters.')
    this.minute = 0
    this.delta = zeros()
    this.fields = sources.map((v) => Float64Array.from(v))
    this.tracer = zeros()
    this.gradient = Array.from({ length: 4 }, () => [zeros(), zeros()])
    this.xy = new Float32Array(3 * m)
    this.spot = new Int32Array(m)
    this.type = new Int16Array(m)
    this.g = new Int16Array(m)
    this.v = new Float32Array(m * 3)
    this.bias = new Float32Array(4 * m)
    this.hops = 0
    this.start = new Int32Array(m)
    this.density = zeros()
    this.repulsion = [zeros(), zeros()]
    this.stress = zeros()
    this.speed = data.types.map(
      (g) =>
        ({ B: 6, CD4: 9, CD8: 10, T: 9, Treg: 8, NK: 7, DC: 3, Myeloid: 2, Plasma: 1 })[g] || 0,
    )
    const columns = ['CXCR5', 'CCR7', 'CCR7', 'CXCR4'].map((k) => data.genes?.indexOf(k) ?? -1)
    for (let h = 0; h < m; h++) {
      const id = this.rows[h],
        t = data.rows[id][0],
        a = this.priors[t],
        i = a.sample(r),
        c = 3 * h
      this.g[h] = this.groups[t]
      this.type[h] = t
      this.spot[h] = this.start[h] = i
      this.density[i]++
      const [x, y, z] = s.xy[i],
        angle = 2 * Math.PI * r(),
        radius = 46 * Math.sqrt(r())
      this.xy[c] = x + radius * Math.cos(angle)
      this.xy[c + 1] = y + radius * Math.sin(angle)
      this.xy[c + 2] = (2 * r() - 1) * z
      for (let k = 0; k < 4; k++) {
        const baseline = a.sensitivities[k]
        const v = columns[k] < 0 ? null : data.expression[id][columns[k]]
        this.bias[4 * h + k] = v === null ? baseline : 0.65 * baseline + (0.35 * v) / (v + 1)
      }
    }
    this.origin = this.xy.slice()
  }
  pulse(i) {
    this.tracer[i] += 1
  }
  advance(minutes = 1) {
    for (let t = 0; t < minutes; t++) {
      for (let k = 0; k < 6; k++) {
        const f = k === 5 ? this.tracer : this.fields[k]
        if (this.mesh) this.mesh.transport(k, f, this.delta, this.rate)
        else
          for (let step = 0; step < 2; step++)
            transport(f, this.delta, this.rate, sources[k], k === 5 ? 0 : 0.018)
        if (k >= 4) continue
        const [u, v] = this.gradient[k]
        u.fill(0)
        v.fill(0)
        for (const [i, j] of s.edges) {
          const diff = (f[j] - f[i]) / 300
          const dx = diff * (s.xy[j][0] - s.xy[i][0]),
            dy = diff * (s.xy[j][1] - s.xy[i][1])
          u[i] += dx
          u[j] += dx
          v[i] += dy
          v[j] += dy
        }
      }
      // A projected cell-density penalty. The stress increases continuously
      // with occupancy and contains no desired B/T ratio or zone template.
      const [rx, ry] = this.repulsion
      rx.fill(0)
      ry.fill(0)
      if (this.crowding) {
        for (let i = 0; i < n; i++) this.stress[i] = Math.log1p(this.density[i])
        for (const [i, j] of s.edges) {
          const diff = ((this.stress[i] - this.stress[j]) * this.crowding) / 300
          const dx = diff * (s.xy[j][0] - s.xy[i][0]),
            dy = diff * (s.xy[j][1] - s.xy[i][1])
          rx[i] += dx
          rx[j] += dx
          ry[i] += dy
          ry[j] += dy
        }
      }
      this.move()
      this.minute++
    }
  }
  move() {
    const { xy, spot, v, rng, bias } = this
    for (let h = 0; h < this.rows.length; h++) {
      if (this.alive && !this.alive[h]) continue
      const speed =
        this.speed[this.type[h]] *
        (this.mesh ? this.mobility[h] * this.mesh.permissive[spot[h]] : 1)
      if (!speed) continue
      const i = spot[h],
        c = 3 * h
      let dx = 0,
        dy = 0
      for (let k = 0; k < 4; k++) {
        const sensitivity = bias[4 * h + k] * this.weights[k]
        dx += sensitivity * this.gradient[k][0][i]
        dy += sensitivity * this.gradient[k][1][i]
      }
      // Persistent random velocity with bounded chemotactic drift.
      const f = (3 * this.taxis) / (1 + 4 * Math.sqrt(dx * dx + dy * dy))
      const vx = (v[c] = 0.48 * v[c] + (rng() - 0.5) * 1.65 + f * dx + this.repulsion[0][i])
      const vy = (v[c + 1] = 0.48 * v[c + 1] + (rng() - 0.5) * 1.65 + f * dy + this.repulsion[1][i])
      const vz = (v[c + 2] = 0.48 * v[c + 2] + (rng() - 0.5) * 1.65)
      const scale = speed / Math.max(0.75, Math.sqrt(vx * vx + vy * vy + vz * vz))
      const x = xy[c] + scale * vx,
        y = xy[c + 1] + scale * vy
      let next = i,
        best = (x - s.xy[i][0]) ** 2 + (y - s.xy[i][1]) ** 2
      if (best > 2200)
        for (const j of neighbors[i]) {
          const d = (x - s.xy[j][0]) ** 2 + (y - s.xy[j][1]) ** 2
          if (d < best) {
            best = d
            next = j
          }
        }
      if (best < 3600 && Math.abs(xy[c + 2]) <= s.xy[next][2]) {
        if (i !== next) {
          this.density[i]--
          this.density[next]++
          spot[h] = next
          this.hops++
        }
        xy[c] = x
        xy[c + 1] = y
      } else {
        v[c] *= -1
        v[c + 1] *= -1
      }
      const z = xy[c + 2] + scale * vz
      if (Math.abs(z) <= s.xy[spot[h]][2]) xy[c + 2] = z
      else v[c + 2] *= -1
    }
  }
  info(h) {
    const id = this.rows[h],
      row = id === null ? [this.type[h], -1, -1, -1, -1, -1, -1] : this.data.rows[id],
      t = row[0],
      group = this.data.types[t],
      state = this.data.states[t],
      i = this.spot[h]
    return {
      id,
      row,
      t,
      group,
      state,
      i,
      pt: this.data.pt?.[id] ?? null,
      context: stateScore(group, state, i),
      position: Array.from(this.xy.subarray(3 * h, 3 * h + 3)),
      label: this.data.categories.type[t],
      region: s.names[s.regions[i]],
    }
  }
}
