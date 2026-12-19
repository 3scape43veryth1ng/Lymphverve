import { Observer } from '../naive/observer.js'
import { d2 } from '../naive/tissue.js'
export const cuts = [0.65, 0.7, 0.75]
export function components(points, cut, face = false) {
  const groups = [],
    map = new Int32Array(points.length).fill(-1)
  let total = 0
  for (const p of points) {
    if (map[p.id] >= 0 || p.fraction < cut) continue
    const ids = [p.id],
      id = groups.length
    map[p.id] = id
    let x = 0,
      y = 0,
      z = 0
    for (let i = 0; i < ids.length; i++) {
      const q = points[ids[i]]
      x += q.x
      y += q.y
      z += q.z
      for (const k of q.links)
        if (map[k] < 0 && points[k].fraction >= cut && (!face || d2(q, points[k]) <= 144)) {
          ids.push(k)
          map[k] = id
        }
    }
    const n = ids.length
    total += n
    groups.push({ id, ids, n, x: x / n, y: y / n, z: z / n })
  }
  const large = groups.filter((g) => g.n >= 14).sort((a, b) => b.n - a.n)
  const max = large[0]?.n ?? 0
  return {
    large,
    groups,
    map,
    total,
    share: total ? max / total : 0,
    giant: +(total >= 28 && max / total >= 0.8),
  }
}
export function inherit(g, next, ratio = 0.5) {
  const counts = new Map()
  for (const i of g.ids) {
    const id = next.map[i]
    if (id !== -1) counts.set(id, (counts.get(id) || 0) + 1)
  }
  let hit
  for (const [i, n] of counts) {
    const q = next.groups[i]
    if (q.n >= 14 && n >= g.n * ratio && (!hit || n > hit.n)) hit = { q, n, iou: n / (g.n + q.n - n) }
  }
  return hit
}
export function transitions(last, current) {
  const origins = new Map()
  for (const g of last.large) {
    const h = inherit(g, current)
    if (!h) continue
    if (!origins.has(h.q)) origins.set(h.q, [])
    origins.get(h.q).push(g)
  }
  return origins
}
export function verify(a, b, after) {
  return after.every((map) => {
    const u = inherit(a, map),
      v = inherit(b, map)
    return u && v && u.q === v.q
  })
}
export class Assay extends Observer {
  constructor(sim) {
    super(sim)
    this.last = []
    this.steps = 0
    this.tracks = 0
  }
  sample(labels) {
    this.labels.set(labels)
    this.samples()
    const rows = cuts.map((cut, k) => {
      const last = this.last[k]
      const raw = components(this.points, cut)
      const regions = this.detect(cut, last?.regions)
      for (const r of regions) {
        const group = raw.large.find((q) => d2(q, r) < 1e-7 && q.n === r.probes)
        if (!group) throw Error('Component mismatch')
        group.r = r
        r.group = group.id
        r.run = r.fdc > 0 ? 1 : 0
        r.track = ++this.tracks
      }
      const events = []
      if (last) {
        const back = transitions(raw, last)
        for (const [dst, orig] of transitions(last, raw)) {
          if (orig.length > 1) {
            for (let i = 0; i < orig.length; i++)
              for (const b of orig.slice(i + 1)) events.push([orig[i], b, dst])
            continue
          }
          const src = orig[0]
          const old = src.r,
            r = dst.r
          if (!r || !old || !r.fdc || !old.fdc || d2(old, r) > 32 ** 2) continue
          const h = inherit(src, raw),
            rev = back.get(src)
          if (h.iou < 0.4 || rev?.length !== 1 || rev[0] !== dst) continue
          r.run = old.run + 1
          r.track = old.track
        }
      }
      const pairs = []
      for (let i = 0; i < regions.length; i++) {
        const a = regions[i]
        for (const b of regions.slice(i + 1)) {
          if (!a.fdc || !b.fdc || raw.giant || d2(a, b) < (a.R + b.R) ** 2) continue
          const key = [a.track, b.track].sort().join('-')
          const duration = 1 + (last?.pairs.find((p) => p.key === key)?.duration ?? 0)
          pairs.push({ key, duration })
        }
      }
      const minutes = Math.max(0, ...pairs.map((p) => 10 * (p.duration - 1)))
      const measures = {
        count: raw.large.length,
        area: raw.total,
        share: raw.share,
        giant: raw.giant,
        candidate: regions.length,
        old30: regions.filter((r) => r.streak >= 4).length,
        fdc30: regions.filter((r) => r.streak >= 4 && r.fdc > 0).length,
        tracks120: regions.filter((r) => r.run >= 13).length,
        pairs: pairs.length,
        minutes,
        stable: +(minutes >= 120),
        joins: events.length,
      }
      return { ...raw, regions, pairs, events, measures }
    })
    this.last = rows
    this.steps++
    return rows
  }
}
