import { Simulation } from './simulation.js'
import { arms } from './arms.js'
import fs from 'node:fs'
import { gzipSync } from 'node:zlib'
const [dir, arm, seed] = process.argv.slice(2)
if (!(arm in arms)) throw Error(arm)
const s = new Simulation({ seed: +seed, ...arms[arm] })
const obs = []
do {
  if (s.time % 120 === 0) {
    const cells = s.cells
      .filter((c) => [0, 1, 5].includes(c.t))
      .map((c) => [
        c.uid,
        c.t,
        c.x,
        c.y,
        c.z,
        c.reg,
        ...(c.t === 5 ? [...c.w, c.lt, c.tnf, c.rna[4] * c.multiplier, c.rna[5], c.rna[6]] : []),
      ])
    obs.push({ time: s.time, scale: s.scale, cells })
  }
  if (s.time === 1200) break
  s.step()
} while (true)
fs.mkdirSync(dir, { recursive: true })
fs.writeFileSync(
  dir + '/' + arm + '-' + seed + '.gz',
  gzipSync(JSON.stringify({ arm, seed: +seed, obs, history: s.history }), { level: 1 }),
)
console.log(arm, seed, s.history.at(-1).sep.toFixed(3))
