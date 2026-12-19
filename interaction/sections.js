// An independent replay of the three default trajectories, for held-out geometry checks.
import fs from 'node:fs'
import { Simulation } from './live.js'
const [dir, seed, source] = process.argv.slice(2)
fs.mkdirSync(dir, { recursive: true })
const s = new Simulation({ seed: +seed })
const snapshots = []
for (const t of [0, 1200]) {
  while (s.time < t) s.step()
  const cells = s.cells
    .filter((c) => [0, 1, 5].includes(c.t))
    .map((c) => [c.t, c.x * s.scale, c.y * s.scale, c.z * s.scale])
  snapshots.push({ time: t, seed: +seed, cells })
}
if (source) {
  const r = JSON.parse(fs.readFileSync(source + '/model-' + seed + '.json', 'utf8')).rows.at(-1)
  for (const [k, v] of Object.entries(s.history.at(-1))) {
    if (typeof v === 'number' && r[k] !== v) throw Error('Divergent replay ' + k)
  }
}
fs.writeFileSync(dir + '/model-' + seed + '.json', JSON.stringify(snapshots))
