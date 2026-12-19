import { grid8, radius2, inner } from './anatomy.js'
// Output is in physical micrometres, using the same axes as the hex map.
// The capsule is intersected at the midplane, all centre lines clipped to the slab.
export function projectSection(frame, [u, v, w], depth, thick) {
  const { scale: s } = frame
  const result = []
  const colors = {
    in: '#68f5dc',
    out: '#68f5dc',
    sinus: '#77f0cd',
    hev: '#ffe1fd',
    artery: '#ff7084',
    vein: '#5793ff',
    capillary: '#ffb1b5',
    frc: '#c7ff9e',
  }
  function line(kind, a, b) {
    const lo = depth - thick / 2,
      hi = depth + thick / 2
    if (Math.max(a[w], b[w]) < lo || Math.min(a[w], b[w]) >= hi) return
    const delta = b[w] - a[w]
    let t = 0,
      T = 1
    if (delta) {
      const p = (lo - a[w]) / delta,
        q = (hi - a[w]) / delta
      t = Math.max(0, Math.min(p, q))
      T = Math.min(1, Math.max(p, q))
    }
    // Only the intranodal parts of the affine-scaled vessel axes belong on the section.
    if (kind !== 'frc') {
      const inside = (r) => radius2(...a.map((x, i) => (x + r * (b[i] - x)) / s)) <= 1
      const L = inside(t),
        B = inside(T)
      if (!L && !B) return
      if (L !== B) {
        let low = t,
          high = T
        for (let j = 0; j < 14; j++) {
          const mid = (low + high) / 2
          if (inside(mid) === L) low = mid
          else high = mid
        }
        if (!L) t = high
        else T = low
      }
    }
    const p = (r) => [a[u] + (b[u] - a[u]) * r, a[v] + (b[v] - a[v]) * r]
    result.push({
      kind,
      color: colors[kind],
      width: kind === 'frc' ? 1 : kind === 'hev' ? 3.4 : kind === 'capillary' ? 1.2 : 2.35,
      points: [p(t), p(T)],
    })
  }
  for (const l of grid8.lines) {
    const P = l.p.map((p) => p.map((x) => x * s))
    for (let i = 1; i < P.length; i++) line(l.kind, P[i - 1], P[i])
  }
  for (const [i, j] of frame.links) line('frc', frame.net[i], frame.net[j])
  const step = 5,
    bound = [290, 355, 205],
    p = [0, 0, 0]
  p[w] = depth / s
  const fields = []
  for (let x = -bound[u]; x <= bound[u]; x += step) {
    p[u] = x
    const row = []
    for (let y = -bound[v]; y <= bound[v]; y += step) {
      p[v] = y
      row.push([x * s, y * s, radius2(...p)])
    }
    fields.push(row)
  }
  for (let i = 1; i < fields.length; i++)
    for (let j = 1; j < fields[i].length; j++) {
      const c = [fields[i - 1][j - 1], fields[i][j - 1], fields[i][j], fields[i - 1][j]]
      for (const level of [1, inner * inner]) {
        const hits = []
        for (let k = 0; k < 4; k++) {
          const a = c[k],
            b = c[(k + 1) % 4]
          if (a[2] < level === b[2] < level) continue
          const t = (level - a[2]) / (b[2] - a[2])
          hits.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])])
        }
        for (let k = 0; k < hits.length; k += 2)
          result.push({
            kind: level === 1 ? 'capsule' : 'scs',
            width: level === 1 ? 1.6 : 1,
            color: level === 1 ? '#c9d9e8' : '#74e6d4',
            points: [hits[k], hits[k + 1]],
          })
      }
    }
  return result
}
