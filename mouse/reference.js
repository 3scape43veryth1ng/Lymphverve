// Held-out point clouds only. No assignment to simulation state or parameter fitting.
export function readCloud(text) {
  const [header, ...lines] = text.trim().split(/\r?\n/)
  const fields = header.split(',').map((s) => s.trim())
  const world = ['world_x_um', 'world_y_um', 'world_z_um']
  const xyz = world.every((k) => fields.includes(k)) ? world : ['x_um', 'y_um', 'z_um']
  const indices = ['type', ...xyz].map((k) => fields.indexOf(k))
  if (indices.includes(-1)) throw Error('type, x_um, y_um, z_um 열이 필요합니다.')
  const pts = []
  for (const line of lines) {
    if (!line.trim()) continue
    const vals = line.split(',').map((s) => s.trim())
    const [t, ...q] = indices.map((i) => vals[i])
    if (!['T', 'B'].includes(t)) continue
    if (q.some((s) => !s || !Number.isFinite(+s))) throw Error('좌표가 비어 있거나 숫자가 아닙니다.')
    pts.push({ t: +(t === 'B'), x: +q[0], y: +q[1], z: +q[2] })
  }
  if (pts.length > 10000 || !pts.some((c) => c.t === 1) || !pts.some((c) => c.t === 0))
    throw Error('T와 B가 모두 필요합니다. 두 유형을 합쳐 10,000개까지 지원합니다.')
  if (new Set(pts.map((c) => c.z)).size === 1)
    throw Error('평면 자료는 3차원 거리와 직접 비교할 수 없습니다. z 좌표를 확인하세요.')
  return pts
}
export function profile(cells, scale = 1) {
  const pts = cells.filter((c) => c.t < 2),
    b = pts.filter((c) => c.t === 1).length,
    n = pts.length
  const rings = [30, 45, 75, 150, 250].map((r, i) => ({
    lo_um: [0, 30, 45, 75, 150][i],
    hi_um: r,
    nB: b,
    nT: n - b,
    bb: 0,
    bt: 0,
    tt: 0,
  }))
  const expected = n > 1 && b > 0 && b < n ? 100 * (1 - (2 * b * (n - b)) / n / (n - 1)) : null
  for (let i = 1; i < n; i++) {
    const a = pts[i]
    for (let j = 0; j < i; j++) {
      const c = pts[j],
        d2 = ((a.x - c.x) ** 2 + (a.y - c.y) ** 2 + (a.z - c.z) ** 2) * scale * scale
      if (d2 > 62500) continue
      const r = rings[d2 <= 900 ? 0 : d2 <= 2025 ? 1 : d2 <= 5625 ? 2 : d2 <= 22500 ? 3 : 4]
      if (a.t !== c.t) r.bt++
      else if (a.t) r.bb++
      else r.tt++
    }
  }
  return rings.map((r) => {
    const tot = r.bb + r.bt + r.tt
    return {
      ...r,
      expected,
      sep: expected === null || !tot ? null : (100 * (r.tt + r.bb)) / tot - expected,
    }
  })
}
