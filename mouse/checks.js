// Secondary diagnostic. Hold anatomy-specific B and T totals fixed and
// randomize labels within each physical compartment. Never move a cell.
export function stratified(cells, scale = 1, seed = 123, permutations = 199) {
  const strata = Array.from({ length: 4 }, () => []),
    pts = cells.filter((c) => c.t <= 1)
  const labels = Uint8Array.from(pts, (c) => c.t)
  for (let i = 0; i < pts.length; i++) strata[pts[i].reg].push(i)
  const props = strata.map((group) => group.reduce((s, i) => s + labels[i], 0) / (group.length || 1))
  const bands = [30, 45, 75, 150, 250].map((r) => ({
    r,
    n: 0,
    bb: 0,
    tt: 0,
    bt: 0,
    expected: 0,
    cond: 0,
  }))
  const edges = []
  for (let i = 0; i < pts.length; i++) {
    const p = pts[i],
      x = props[p.reg],
      n = strata[p.reg].length
    for (let j = 0; j < i; j++) {
      const q = pts[j],
        d2 = ((p.x - q.x) ** 2 + (p.y - q.y) ** 2 + (p.z - q.z) ** 2) * scale * scale
      if (d2 > 62500) continue
      const band = bands[d2 <= 900 ? 0 : d2 <= 2025 ? 1 : d2 <= 5625 ? 2 : d2 <= 22500 ? 3 : 4]
      band.n++
      if (p.t !== q.t) band.bt++
      else if (p.t) band.bb++
      else band.tt++
      const y = props[q.reg]
      band.cond += p.reg === q.reg ? 1 - (2 * x * (1 - x) * n) / (n - 1) : x * y + (1 - x) * (1 - y)
      if (d2 <= 2025) edges.push(i, j)
    }
  }
  const n = pts.length,
    b = labels.reduce((s, i) => s + i, 0)
  const expected = n > 1 ? 100 * (1 - (2 * b * (n - b)) / n / (n - 1)) : null
  const valid = b > 0 && b < n
  function metric(a, lo) {
    const { n, bb, tt, bt } = a
    const ok = n && valid
    const same = ok ? (100 * (bb + tt)) / n : null
    const conditional = ok ? (100 * a.cond) / n : null
    return {
      lo_um: lo,
      hi_um: a.r,
      nB: b,
      nT: pts.length - b,
      bb,
      tt,
      bt,
      same,
      expected: ok ? expected : null,
      sep: ok ? same - expected : null,
      conditional,
      sep_cond: ok ? same - conditional : null,
    }
  }
  const a = bands[0],
    h = bands[1]
  const local = metric(
    { ...h, n: h.n + a.n, bb: h.bb + a.bb, tt: h.tt + a.tt, bt: h.bt + a.bt, cond: h.cond + a.cond },
    0,
  )
  const intervals = bands.map((it, k) => metric(it, k ? bands[k - 1].r : 0))
  const nulls = []
  if (local.same !== null)
    for (let s = 0; s < permutations; s++) {
      for (const group of strata)
        for (let k = group.length - 1; k > 0; k--) {
          seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0
          const i = group[k],
            j = group[Math.floor((seed * (k + 1)) / 4294967296)]
          const t = labels[i]
          labels[i] = labels[j]
          labels[j] = t
        }
      let hits = 0
      for (let k = 0; k < edges.length; k += 2) hits += labels[edges[k]] === labels[edges[k + 1]]
      nulls.push((200 * hits) / edges.length - local.conditional)
    }
  nulls.sort((a, b) => a - b)
  const p = nulls.length
    ? (1 + nulls.filter((s) => s >= local.sep_cond - 1e-10).length) / (1 + nulls.length)
    : null
  return {
    intervals,
    local: {
      ...local,
      lo: nulls[Math.floor(0.025 * permutations)] ?? null,
      hi: nulls[Math.floor(0.975 * permutations)] ?? null,
      p,
    },
  }
}

// Directed edges pooled within each focal lineage. This descriptive statistic
// weights cells by degree. Compare with the available fraction excluding self.
export function lineage({ bb, tt, bt, nB, nT }) {
  const n = nB + nT
  const v = (count, hom) =>
    n > 1 && count > 0 && count < n && 2 * hom + bt > 0
      ? 100 * ((2 * hom) / (2 * hom + bt) - (count - 1) / (n - 1))
      : null
  return { b_neighbor_pp: v(nB, bb), t_neighbor_pp: v(nT, tt) }
}
