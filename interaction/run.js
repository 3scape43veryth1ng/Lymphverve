import { arms as primary, second, stability } from './arms.js'
const arms = { ...primary, ...second, ...stability }
import { Simulation } from './live.js'
import fs from 'node:fs'
const [dir, arm, number] = process.argv.slice(2)
const seed = +number
if (!Object.hasOwn(arms, arm)) throw Error(arm)
const s = new Simulation({
  ...arms[arm],
  seed,
  ...(process.env.LEGACY_TIE === '1' ? { legacyTie: 1 } : {}),
})
const rows = []
const observe = () => {
  const v = s.history.at(-1)
  if (Object.values(v).some((a) => typeof a === 'number' && !Number.isFinite(a)))
    throw Error('nonfinite')
  rows.push({ arm, seed, ...v, frc: s.nodes.length })
}
observe()
while (s.time < 1200) {
  s.step()
  if (s.time % 60 === 0) observe()
}
const pairs = s.net.closed.concat(s.net.active.map((p) => s.net.record(p)))
const data = { rows, pairs: pairs.map((x) => ({ arm, seed, ...x })) }
fs.writeFileSync(dir + '/' + arm + '-' + seed + '.json', JSON.stringify(data))
const z = rows.at(-1)
console.log(
  arm,
  seed,
  z.formed,
  z.helped,
  z.over600,
  z.fdc,
  z.persistent,
  z.b_pp.toFixed(2),
  z.LV.toFixed(3),
)
