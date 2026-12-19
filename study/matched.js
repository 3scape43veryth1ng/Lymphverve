// Cross two independently selectable material templates. The lymphocyte bank
// does not read which of the two graphs the experiment is actually using.
import { cell, density, initial, network } from '../organ/seed.js'
import { rewire } from './rewire.js'
import { distance3 } from '../organ/anatomy.js'

export function matched(F, P, banks = [301, 302]) {
  if (!banks.includes(F) || !banks.includes(P) || !banks.includes(301))
    throw Error('Choose an available seed bank')
  return (cfg, unit, share) => {
    if (cfg.length !== 252 || cfg.init !== 'access')
      throw Error('The matched bank uses 252 µm, HEV.')
    const sets = {}
    const gap = Math.cbrt((Math.SQRT2 * 0.825) / density) / (unit * Math.SQRT2)
    const lattice = (p) =>
      Math.round(p.x / gap) + 128 * Math.round(p.y / gap) + 16384 * Math.round(p.z / gap)
    for (const seed of banks) {
      const free = []
      const s = initial({ seed, init: 'access' }, unit, share, free)
      sets[seed] = { ...s, free }
    }
    const ref = sets[301],
      n = ref.nodes.length,
      bank = sets[P]
    const blocked = new Set(Object.values(sets).flatMap((s) => s.nodes.slice(0, n).map(lattice)))
    const free = bank.free.filter((p) => !blocked.has(lattice(p)))
    const candidates = [0, 1, 2, 3].map((t) => bank.cells.filter((c) => c.t === t))
    const cursor = [0, 0, 0, 0]
    let moved = 0,
      totalShift = 0,
      maxShift = 0
    const make = (a, pos, source) =>
      cell(
        cfg.sizeSeed ?? cfg.seed,
        a.uid,
        a.t,
        pos,
        source.source,
        source.entry,
        cfg.motionSeed ?? cfg.seed,
      )
    // UID, type and radius are identical across all matched runs. Original
    // HEV endpoint order within cell type is retained up to common counts.
    const cells = ref.cells.map((a, i) => {
      if (a.t === 4) return make(a, sets[F].nodes[i], sets[F].nodes[i])
      const q = candidates[a.t][cursor[a.t]++]
      if (!q) throw Error('Cannot balance cell types')
      if (!blocked.has(lattice(q))) return make(a, q, q)
      let best = Infinity,
        index = -1
      for (let j = 0; j < free.length; j++) {
        const d = distance3(q, free[j]) * unit
        if (d < best) {
          index = j
          best = d
        }
      }
      if (index < 0) throw Error('No vacant site')
      ++moved
      totalShift += best
      maxShift = Math.max(maxShift, best)
      return make(a, free.splice(index, 1)[0], q)
    })
    if (new Set(cells.map(lattice)).size !== cells.length) throw Error('Duplicate site')
    const nodes = cells.slice(0, n)
    const original = network(nodes, unit)
    const edges = cfg.rewireSeed ? rewire(nodes, original, unit, cfg.rewireSeed) : original
    return {
      cells,
      nodes,
      edges,
      initial: {
        ...ref.initial,
        fallback: bank.initial.fallback,
        bankF: F,
        bankP: P,
        rewireSeed: cfg.rewireSeed || null,
        reserved: blocked.size,
        relocated: moved,
        meanShift_um: totalShift / Math.max(1, moved),
        maxShift_um: maxShift,
        omittedCells: bank.initial.N - bank.nodes.length - (ref.initial.N - n),
        omittedNodes: sets[F].nodes.length - n,
      },
    }
  }
}
