// The only spatial template in the maintenance experiment. It is built once, before t = 0.
import { deform, grid8 as g, distance3, radius2 } from '../organ/anatomy.js'
import { cell, density, initial } from '../organ/seed.js'
import { matched } from '../study/matched.js'
import { defaults } from '../atlas/integrate.js'

export const banks = [301, 302, 303, 304]
export const s = 0.36
const sq = (a, b) => (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
export function prepattern(make) {
  return (cfg, unit, share) => {
    const tissue = make(cfg, unit, share)
    const lymph = tissue.cells.filter((a) => a.t < 2)
    // Three cortical maxima. No per-site score or compartment label survives the call.
    const centers = [
      [0.05, 0.76, 0.08],
      [-0.84, -0.015, -0.04],
      [0.12, -0.77, 0.06],
    ].map((p) => {
      const [x, y, z] = deform(...p)
      return { x, y, z }
    })
    const ranked = lymph
      .map((a) => ({
        a,
        score: Math.min(...centers.map((p) => sq(p, a))) - 19500 * radius2(a.x, a.y, a.z),
      }))
      .sort((a, b) => a.score - b.score)
    const b = lymph.filter((a) => a.t === 1).length
    const groups = [ranked.slice(b), ranked.slice(0, b)]
    const cursor = [0, 0]
    tissue.cells = tissue.cells.map((a) => {
      if (a.t >= 2) return a
      const p = groups[a.t][cursor[a.t]++].a
      return cell(
        cfg.sizeSeed ?? cfg.seed,
        a.uid,
        a.t,
        p,
        'Initial resident',
        -1,
        cfg.motionSeed ?? cfg.seed,
      )
    })
    // Initial stromal state depends only on adjacent cells. It remains free to change.
    for (const node of tissue.nodes) {
      let B = 0,
        T = 0
      for (const a of tissue.cells)
        if (a.t < 2 && sq(node, a) * unit * unit < 22 ** 2) a.t ? B++ : T++
      const f = B / (B + T + 1)
      node.fdc = 0.92 * f ** 3
      node.high = (1 - node.fdc) * (1 - f)
      node.low = 1 - node.fdc - node.high
    }
    return tissue
  }
}
export function seedBank(F, P, M, pattern) {
  if (!['anatomical', 'mixed'].includes(pattern)) throw Error('Choose a starting pattern')
  const make = matched(F, P, banks)
  const cfg = { seed: 301, motionSeed: M, init: 'access', length: 252 }
  const state = (pattern === 'anatomical' ? prepattern(make) : make)(cfg, s, defaults.bShare)
  const free = []
  const base = initial({ seed: P, init: 'access' }, s, defaults.bShare, free)
  const gap = Math.cbrt((Math.SQRT2 * 0.825) / density) / (s * Math.SQRT2)
  const lattice = (a) =>
    Math.round(a.x / gap) + 128 * Math.round(a.y / gap) + 16384 * Math.round(a.z / gap)
  const taken = new Set(state.cells.map(lattice))
  const empty = base.cells.concat(free).filter((a) => !taken.has(lattice(a)))
  const slots = state.cells
    .filter((a) => a.t < 2)
    .concat(empty)
    .map(({ x, y, z }, id) => ({ x, y, z, id, i: g.at(x, y, z) }))
  if (new Set(slots.map(lattice)).size !== slots.length) throw Error('Duplicate material site')
  return { ...state, slots }
}
export function neighbors(slots) {
  const cellSize = 10 / s,
    key = (p) =>
      Math.floor(p.x / cellSize) +
      128 * Math.floor(p.y / cellSize) +
      16384 * Math.floor(p.z / cellSize)
  const bins = new Map()
  for (const a of slots) {
    const k = key(a)
    if (!bins.has(k)) bins.set(k, [])
    bins.get(k).push(a)
  }
  for (const a of slots) {
    const links = []
    for (let x = -1; x <= 1; x++)
      for (let y = -1; y <= 1; y++)
        for (let z = -1; z <= 1; z++) {
          for (const b of bins.get(key(a) + x + 128 * y + 16384 * z) || [])
            if (a !== b && distance3(a, b) * s <= 9.8) links.push(b.id)
        }
    a.near = Int32Array.from(links)
  }
}
