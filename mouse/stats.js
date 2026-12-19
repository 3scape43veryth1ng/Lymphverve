// Pair graph based purely on observed T/B coordinates in the current physical frame.
const offsets = []
for (let x = -1; x <= 1; x++)
  for (let y = -1; y <= 1; y++) for (let z = -1; z <= 1; z++) offsets.push(x + 32 * y + 1280 * z)
export function measure(cells, scale = 1, radius = 45, permutations = 0, seed = 123) {
  const r = radius / scale,
    head = new Int32Array(32 * 40 * 28).fill(-1),
    next = new Int32Array(cells.length)
  let n = 0,
    b = 0,
    bb = 0,
    tt = 0,
    bt = 0
  const labels = [],
    edges = []
  for (let j = 0; j < cells.length; j++) {
    const c = cells[j]
    if (c.t > 1) continue
    const i =
      Math.floor((c.x + 310) / r) + 32 * Math.floor((c.y + 410) / r) + 1280 * Math.floor((c.z + 255) / r)
    for (const off of offsets)
      for (let k = head[i + off]; k >= 0; k = next[k]) {
        const q = cells[k],
          x = c.x - q.x,
          y = c.y - q.y,
          z = c.z - q.z
        if (x * x + y * y + z * z > r * r) continue
        if (c.t !== q.t) bt++
        else if (c.t) bb++
        else tt++
        if (permutations) edges.push(j, k)
      }
    if (permutations) labels.push(j)
    n++
    b += c.t
    next[j] = head[i]
    head[i] = j
  }
  const pairs = bb + tt + bt
  if (!pairs || !b || b === n) return { sep: null, same: null, expected: null, bb, tt, bt }
  const expected = 100 * (1 - (2 * b * (n - b)) / (n * (n - 1))),
    same = (100 * (bb + tt)) / pairs
  const res = { sep: same - expected, same, expected, bb, tt, bt }
  if (permutations) {
    const t = cells.map((c) => c.t),
      nulls = []
    for (let i = 0; i < permutations; i++) {
      for (let j = n - 1; j > 0; j--) {
        seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0
        const a = labels[j],
          q = labels[Math.floor((seed * (j + 1)) / 4294967296)],
          v = t[q]
        t[q] = t[a]
        t[a] = v
      }
      let hits = 0
      for (let k = 0; k < edges.length; k += 2) if (t[edges[k]] === t[edges[k + 1]]) hits++
      nulls.push((100 * hits) / pairs - expected)
    }
    nulls.sort((a, b) => a - b)
    res.lo = nulls[Math.floor(0.025 * permutations)]
    res.hi = nulls[Math.floor(0.975 * permutations)]
    res.p = (1 + nulls.filter((v) => v >= res.sep).length) / (1 + permutations)
  }
  return res
}
