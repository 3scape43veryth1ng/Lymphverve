// Hourly replay in material coordinates. No information from this file feeds the simulator.
import { reader } from '../study/probes.js'
import { maskPoints } from '../study/mask.js'
import { components } from '../boundary/assay.js'
import { grid8 as g, radius2 } from '../organ/anatomy.js'
import { adjustedThreshold } from '../v10/diagnose.js'
import { Random } from '../mouse/simulation.js'
import { rngShuffle } from '../organ/seed.js'

const mean = (a, f) => (a.length ? a.reduce((s, v) => s + f(v), 0) / a.length : null)
const bShare = (a) => mean(a, (v) => v.t)
const radialGap = (sites, labels) => {
  let b = 0,
    t = 0,
    n = 0
  sites.forEach((a, i) => {
    if (labels[i]) {
      b += a.r
      n++
    } else t += a.r
  })
  return b / n - t / (sites.length - n)
}
function regionStats(ob, labels, cut, fdc) {
  ob.labels.set(labels)
  ob.samples()
  const group = components(ob.points, cut)
  const peak = group.large[0]
  const fdcInside = fdc.filter((a) => {
    let best = Infinity,
      id = -1
    for (const p of ob.points) {
      const d = (a.x - p.x) ** 2 + (a.y - p.y) ** 2 + (a.z - p.z) ** 2
      if (d < best) {
        best = d
        id = p.id
      }
    }
    return group.map[id] >= 0 && group.groups[group.map[id]].n >= 14
  })
  return {
    count: group.large.length,
    total: group.total,
    main: peak?.n ?? 0,
    share: group.share,
    fdc: fdcInside.length,
  }
}
export function zones(snapshot, obs, start) {
  const s = 0.36,
    sites = [],
    fdc = [],
    labels = []
  let activation = 0,
    differentiation = 0
  for (const [uid, t, px, py, pz, , score, , , , act, diff] of snapshot.rows) {
    const x = px / snapshot.scale,
      y = py / snapshot.scale,
      z = pz / snapshot.scale
    const p = {
      x: x * s,
      y: y * s,
      z: z * s,
      t,
      uid,
      i: g.at(x, y, z),
      r: Math.sqrt(radius2(x, y, z)),
    }
    if (t === 4 && score >= 0.5) fdc.push(p)
    if (t >= 2) continue
    sites.push({ ...p, id: sites.length })
    activation = Math.max(activation, act)
    differentiation = Math.max(differentiation, diff)
    labels.push(t)
  }
  const T = sites.filter((p) => !p.t),
    B = sites.filter((p) => p.t)
  if (T.length !== obs.T || B.length !== obs.B || fdc.length !== obs.fdc)
    throw Error('Wrong snapshot')
  const obs3 = maskPoints(reader({ sites, s, frc: fdc }))
  const b = regionStats(obs3, labels, 0.7, fdc)
  const t = regionStats(
    obs3,
    labels.map((v) => 1 - v),
    0.7,
    [],
  )
  const adjusted = regionStats(obs3, labels, adjustedThreshold(start, obs), [])
  const radial = sites.slice().sort((a, b) => a.r - b.r)
  const n = Math.floor(radial.length / 3)
  const inner = bShare(radial.slice(0, n)),
    outer = bShare(radial.slice(-n))
  const r = new Random(78231 + snapshot.time),
    permuted = labels.slice()
  const gap = radialGap(sites, labels)
  const nullGap = Array.from({ length: 199 }, () => radialGap(sites, rngShuffle(permuted, r))).sort(
    (a, b) => a - b,
  )
  return {
    radius_T: mean(T, (a) => a.r),
    radius_B: mean(B, (a) => a.r),
    gap,
    gap_null_lo: nullGap[4],
    gap_null_hi: nullGap[194],
    inner_B: inner,
    outer_B: outer,
    outer_minus_inner_B: outer - inner,
    sinus_fraction_T: mean(T, (a) => g.exit[a.i]),
    sinus_fraction_B: mean(B, (a) => g.exit[a.i]),
    probes: obs3.points.length,
    B_components: b.count,
    T_components: t.count,
    T_main: t.main,
    T_total: t.total,
    T_largest_share: t.share,
    B_total: b.total,
    B_main: b.main,
    B_largest_share: b.share,
    adjusted_B_components: adjusted.count,
    FDC_near_B: b.fdc,
    FDC_total: fdc.length,
    FDC_radius: mean(fdc, (a) => a.r),
    activation,
    differentiation,
  }
}
