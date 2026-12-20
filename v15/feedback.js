// Initial expression is an initial condition. No tissue labels or spatial targets
// are available to these updates. All concentrations are relative.
const mean = (a) => a.reduce((s, v) => s + v, 0) / a.length
export function release(m) {
  const mesh = m.mesh,
    n = m.density.length
  // Mutable copies are essential for independent seeded simulations.
  for (const k of ['lt', 'collagen', 'hev', 'lymph']) mesh[k] = mesh[k].slice()
  for (const k of ['B', 'T', 'help']) mesh[k] = new Float64Array(n)
  mesh.bulk = 1
  mesh.evolving = true
  mesh.base = null
  mesh.natural = new Float64Array(mesh.weight.length).fill(1)
  m.helper = new Float64Array(n)
  m.gcCount = new Float64Array(n)
  m.localGC = new Float64Array(n)
  m.localB = new Float64Array(n)
  m.localT = new Float64Array(n)
}
export function feedback(m) {
  const q = m.mesh,
    n = m.density.length
  m.helper.fill(0)
  m.gcCount.fill(0)
  const phys = m.physiology
  phys?.inputs?.reset()
  phys?.tnf.fill(0)
  phys?.helperInput.fill(0)
  let engaged = 0
  for (let h = 0; h < m.rows.length; h++) {
    if (!m.alive[h]) continue
    const i = m.spot[h],
      state = m.profile(h)?.state ?? m.data.states[m.type[h]]
    if (m.g[h] === 0 && state === 'GC') m.gcCount[i]++
    if (m.g[h] === 1 && state === 'Tfh') m.helper[i]++
    if (phys) {
      phys.inputs?.accumulate(i, m.profile(h))
      if (m.g[h] <= 4) phys.tnf[i] += m.profile(h)?.tnf ?? 0
      if (m.g[h] === 1 && state === 'Tfh') phys.helperInput[i] += m.profile(h)?.help ?? 0
    }
    engaged += m.signal[h]
  }
  const reference = m.initial,
    load = Math.log((1 + m.active) / (1 + reference))
  const logV = Math.log(m.volumeRatio)
  const stretch = mean(q.strain)
  // Dimensionless Kelvin–Voigt bulk response. The reference volume is a stress-free
  // configuration, with rising resistance as the capsule stretches.
  const contractile = (0.35 + mean(q.weight) * 0.35) / (1 + 4 * stretch)
  const stress =
    0.72 * (load - logV) + (0.4 * engaged) / (1 + m.active) - contractile * logV - 0.6 * logV ** 3
  const old = m.volumeRatio
  if (m.compliant) m.volumeRatio = Math.exp(logV + (5 / 110) * stress)
  m.scale = Math.cbrt(m.volumeRatio)
  q.bulk = m.scale
  m.stressBulk = stress
  q.perfusion = Math.exp(-0.23 * (load - logV))
  // Conserve solute amounts under bulk expansion before source and exchange terms.
  // The passive tracer already stores amount per voxel and never gets diluted here.
  if (old !== m.volumeRatio)
    for (const f of [...m.fields, m.il7]) for (let i = 0; i < n; i++) f[i] *= old / m.volumeRatio
  const r = q.released
  for (let i = 0; i < n; i++) {
    let b = m.bcount[i],
      t = m.tcount[i],
      gc = m.gcCount[i],
      helper = m.helper[i]
    let dc = m.dcAt[i].length,
      lt = m.ltLoad[i],
      total = m.density[i]
    for (const j of m.neighbors[i]) {
      b += 0.5 * m.bcount[j]
      t += 0.5 * m.tcount[j]
      total += 0.5 * m.density[j]
      lt += 0.5 * m.ltLoad[j]
      helper += 0.5 * m.helper[j]
      gc += 0.5 * m.gcCount[j]
      dc += 0.5 * m.dcAt[j].length
    }
    m.localB[i] = b / (total || 1)
    m.localT[i] = t / (total || 1)
    m.localGC[i] = gc / (total || 1)
    const vol = m.volumeRatio
    q.B[i] = b / (b + 6 * vol)
    q.T[i] = t / (t + 6 * vol)
    q.help[i] = helper / (helper + 2 * vol)
    if (m.minute === 0) continue
    // Effective stromal memory. LT, pericellular matrix and outputs evolve from
    // their prior value, never from a source image reloaded at each timestep.
    q.lt[i] += 0.032 * (lt / (lt + 5 * vol) - q.lt[i])
    const tension = q.strain[i]
    if (q.dynamic) q.collagen[i] += 0.012 * (tension / (0.045 + tension) - q.collagen[i])
    if (phys) {
      phys.update(m, i, lt, dc, helper, gc)
      if (phys.stromal) continue
    }
    const mech = 1 / (1 + 2 * tension)
    const fdc = q.lt[i] * q.B[i] * mech,
      trc = q.lt[i] * q.T[i] * mech
    r[0][i] += 0.018 * (fdc * (1 + 0.25 * q.help[i]) - r[0][i])
    r[1][i] += 0.016 * (trc - r[1][i])
    r[2][i] += 0.011 * ((0.5 * trc + 0.5 * q.lymph[i]) * mech - r[2][i])
    r[3][i] += 0.008 * (q.collagen[i] * mech - r[3][i])
    r[4][i] += 0.017 * ((0.5 * fdc + (0.5 * dc) / (1 + dc)) / (1 + 0.25 * q.B[i]) - r[4][i])
    r[5][i] += 0.012 * (trc / (1 + 0.25 * q.T[i]) - r[5][i])
  }
}
