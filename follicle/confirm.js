import { Simulation } from './live.js'
import { arms, followups, boundaries } from './arms.js'
import { graph, alternate, detect, rules, connect, summaries } from './detector.js'
import { asCSV } from './io.js'
import fs from 'node:fs'
import { radius2 } from '../mouse/flow.js'
const [dir, arm, seed] = process.argv.slice(2)
const cfg = arms[arm] || followups[arm] || boundaries[arm]
if (!cfg) throw Error(arm)
const s = new Simulation({ seed: +seed, ...cfg })
let strict = [],
  loose = [],
  nulls = Array.from({ length: 99 }, () => []),
  rows = []
for (;;) {
  if (s.time % 120 === 0) {
    const g = graph(s.cells, s.scale)
    strict = connect(strict, detect(g, rules.strict))
    loose = connect(loose, detect(g, rules.loose))
    if (s.time >= 960)
      for (let k = 0; k < 99; k++)
        nulls[k] = connect(
          nulls[k],
          detect(g, rules.base, alternate(g, Math.imul(k + 12345, 0x67ab3de1) ^ Number(seed))),
        )
    if (s.time === 600 || s.time === 1200) {
      const h = s.history.at(-1)
      rows.push({
        arm,
        seed,
        time: s.time,
        b_pp: h.b_pp,
        t_pp: h.t_pp,
        candidate: h.candidate,
        persistent: h.persistent,
        strict: summaries(strict).persistent,
        loose: summaries(loose).persistent,
        fdc: h.fdc,
        frc: s.nodes.length,
        fdcNear: h.fdcNear,
        nullMax: s.time === 1200 ? Math.max(...nulls.map((o) => summaries(o).persistent)) : null,
      })
    }
  }
  if (s.time === 1200) break
  s.step()
}
if (arm in boundaries) {
  const percentile = s.cells.filter((c) => c.t === 1).map((c) => radius2(c.x, c.y, c.z))
  const cent = s.regions
    .filter((o) => o.streak >= 3)
    .map(({ ids, ...obj }) => {
      const { x, y, z } = obj
      const [x0, y0, z0] = [x, y, z].map((v) => v / s.scale)
      const r2 = radius2(x0, y0, z0)
      return {
        arm,
        seed,
        time: s.time,
        ...obj,
        x0,
        y0,
        z0,
        radial: Math.sqrt(r2),
        b_percentile: (100 * percentile.filter((v) => v <= r2).length) / percentile.length,
      }
    })
  fs.writeFileSync(dir + '/' + arm + '-' + seed + '.centers', JSON.stringify(cent))
}
fs.writeFileSync(dir + '/' + arm + '-' + seed + '.check', asCSV(rows))
