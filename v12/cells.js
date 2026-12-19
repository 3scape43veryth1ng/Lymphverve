import { Random } from '../mouse/simulation.js'
import { clamp } from '../organ/anatomy.js'
import { diameter } from '../organ/seed.js'

export const volumes = diameter.map((d) => (Math.PI * d ** 3) / 6)
export const chance = (ratePerHour, minutes = 1) => -Math.expm1((-ratePerHour * minutes) / 60)
export const markers = ['Bcl2', 'Cd69', 'Ccr7', 'Cxcr5', 'S1pr1', 'Mki67', 'Irf4', 'Ifng']
export function lymphocyte(id, t, origin, rng) {
  return {
    id,
    t,
    origin,
    clone: id,
    gen: 0,
    born: 0,
    visits: 0,
    resident: 0,
    access: 0,
    ready: 0,
    affinity: rng.next() > 0.964 ? 0.6 + 0.4 * rng.next() : 0,
    act: 0,
    eff: 0,
    cycle: 0,
    signal: 0,
    survival: 0.7,
    steps: 0,
    drive: 0,
  }
}
export function genes(a) {
  const b = a.t,
    x = a.act
  return [
    a.survival,
    x,
    b ? 0.19 + 0.68 * x : 1 - 0.66 * x,
    b ? 0.93 - 0.39 * x : 0.09 + 0.71 * x,
    (1 - x) * (1 - Math.exp(-a.resident / 45)),
    a.cycle,
    a.eff,
    b ? 0 : a.eff * x,
  ]
}
export function updateCell(m, a, p, dt) {
  const env = m.env
  const availability = a.t ? p.baff : p.il7
  // Basal tonic receptor signaling and local cytokine access sustain a Bcl2-like state.
  a.survival += (1 - Math.exp(-dt / 240)) * (availability - a.survival)
  const death =
    (a.t ? 0.00085 : 0.00065) + 0.029 * (1 - a.survival) ** 5 + 0.008 * a.eff * (1 - a.act)
  if (m.life.next() < chance(death, dt)) return -1
  if (!a.affinity || (!a.act && !env.antigen && !env.presentation)) return 0
  const uptake = a.t
    ? env.antigen * (0.26 + p.inlet + 0.5 * p.x5)
    : env.presentation * Number(p.dc) * (0.4 + p.inlet)
  a.signal += (1 - Math.exp(-dt / 110)) * (a.affinity * uptake - a.signal)
  const drive = a.signal / (a.signal + (a.t ? 0.1 : 0.045))
  const help = a.t ? 0.12 + 0.88 * p.help : 1
  const input = drive * help
  a.act += (1 - Math.exp(-dt / (input > a.act ? 90 : 600))) * (input - a.act)
  a.eff += (1 - Math.exp(-dt / 600)) * (clamp((a.act - 0.18) / 0.5) - a.eff)
  a.cycle += (1 - Math.exp(-dt / 420)) * (a.act * a.eff - a.cycle)
  // State-dependent stochastic divisions. Neither a prescribed number of clones nor a fate map.
  return m.division.next() < chance(m.cfg.proliferation * 0.16 * a.cycle, dt) ? 1 : 0
}
export function walk(m) {
  const slots = m.slots,
    occ = m.occ,
    r = m.walk
  // Random sequential exchanges in a crowded 3D material lattice.
  for (let k = 0; k < slots.length; k++) {
    const i = (r.next() * slots.length) | 0,
      a = occ[i]
    if (!a || (a.t && r.next() < 0.29)) continue
    const p = slots[i]
    if (!p.near.length) continue
    const j = p.near[(r.next() * p.near.length) | 0],
      q = slots[j],
      b = occ[j]
    const deltaT = q.r7 - p.r7,
      deltaB = q.x5 - p.x5
    const drive = a.t
      ? (1 - 0.5 * a.act) * deltaB + (0.12 + 0.6 * a.act) * deltaT
      : (1 - 0.58 * a.act) * deltaT + (0.08 + 0.5 * a.act) * deltaB
    const other = !b
      ? 0
      : b.t
        ? (1 - 0.5 * b.act) * deltaB + (0.12 + 0.6 * b.act) * deltaT
        : (1 - 0.58 * b.act) * deltaT + (0.08 + 0.5 * b.act) * deltaB
    const bias =
      m.cfg.taxis * 4.2 * (m.bio ? m.bio.movement(a, b, p, q, deltaT, deltaB) : drive - other)
    if (r.next() < (b ? 0.59 : 1) * Math.min(1, Math.exp(bias))) {
      occ[j] = a
      occ[i] = b
      a.steps++
      if (b) b.steps++
    }
  }
}
export function streams(seed, other) {
  return Object.fromEntries(
    ['walk', 'life', 'division', 'bloodFlow', 'exit', 'identity', 'birth', 'externalDeath'].map(
      (k, i) => [k, new Random(Math.imul(81737, i + 1) ^ (i === 0 ? seed : other))],
    ),
  )
}
