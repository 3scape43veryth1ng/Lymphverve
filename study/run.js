import { Organ } from '../organ/engine.js'
import { grid8 as g } from '../organ/anatomy.js'
import { gzipSync } from 'node:zlib'
import { mkdirSync, writeFileSync, renameSync } from 'node:fs'
import { createHash } from 'node:crypto'
import { performance } from 'node:perf_hooks'

const [mode, f0, p0, m0, condition = 'base', duration = '360'] = process.argv.slice(2)
const [F, P, M] = [f0, p0, m0].map(Number)
if (
  !['native', 'fixed'].includes(mode) ||
  ![F, P, M].every(Number.isSafeInteger) ||
  !Number.isInteger(+duration) ||
  +duration % 10 ||
  +duration < 10
)
  throw Error('Bad design')
const legacy = mode === 'native'
if (legacy && F !== P) throw Error('native F=P only')
const parameters = {
  base: {},
  rewire301: { rewireSeed: 301 },
  rewire302: { rewireSeed: 302 },
  locked: { elastic: 0 },
  guidance: { guidance: 0 },
  staticFlow: { dp: 0 },
  lowFlow: { dp: 7.5 },
  highFlow: { dp: 30 },
  noTaxis: { taxis: 0 },
  weakFeedback: { feedback: 0.75 },
  noFeedback: { feedback: 0 },
  diffuse: { diff: 0.65 },
  noise: { noise: 0.5 },
  traffic302: { trafficSeed: 302 },
  noAdhesion: { adh: 0 },
  noTurnover: { traffic: 0 },
}
if (!Object.hasOwn(parameters, condition)) throw Error('Bad condition')
const id = [mode, F, P, M, condition].join('-')
const t0 = performance.now()
const init = legacy ? undefined : (await import('./matched.js')).matched(F, P)
const sim = new Organ(
  { seed: legacy ? F : 301, quickContact: !legacy, motionSeed: M, ...parameters[condition] },
  {},
  {},
  init,
)
const hash = (rows) => createHash('sha256').update(JSON.stringify(rows)).digest('hex')
const xyz = (a) => [a.x, a.y, a.z]
const hashes = {
  graph: hash([sim.nodes.map(xyz), sim.edges.map((e) => [e.i, e.j, e.rest])]),
  placement: hash(sim.cells.filter((a) => a.t !== 4).map((a) => [a.uid, a.t, ...xyz(a)])),
  radii: hash(sim.cells.map((a) => a.rad)),
  sizes: hash(
    sim.cells.map((a) => a.rad / [6.6, 6.9, 8.5, 8.6, 7.7][a.t]).map((v) => v.toFixed(10)),
  ),
  motion: hash(sim.cells.map((a) => [a.u, a.v, a.w, a.rand.seed, a.rand.spare])),
}
const info = {
  id,
  mode,
  F,
  P,
  M,
  condition,
  duration: +duration,
  cfg: sim.cfg,
  initial: sim.initial,
  hashes,
  links: sim.edges.map((e) => [e.i, e.j, e.rest]),
  active: g.active.map((i) => i),
  unit: sim.unit,
}
const dir = 'study/raw/' + id
mkdirSync(dir, { recursive: true })
writeFileSync(dir + '/meta.json', JSON.stringify(info))
for (;;) {
  const t = sim.time / 60
  const m = sim.metrics()
  if (
    Math.abs(sim.initial.N + sim.entry - sim.exit - sim.cells.length) > 0 ||
    !Number.isFinite(m.fluxError) ||
    sim.cells.some((c) => !Number.isFinite(c.x + c.y + c.z))
  )
    throw Error('bad balance or coordinate')
  const grid = Array.from(g.active, (i) => [
    i,
    ...sim.fluid.c.map((a) => a[i]),
    sim.fluid.bound[i],
    sim.fluid.hyd.speed[i],
  ])
  const rows = sim.cells.map((c) => [c.t, c.x, c.y, c.z, c.uid, c.rad, c.i, c.r5, c.r7])
  const net = sim.nodes.map((a) => [
    a.fdc,
    a.mrc,
    a.lt,
    a.tnf,
    a.traction,
    a.strain,
    a.cx,
    a.c19,
    a.c21,
    a.yap,
    a.degree,
  ])
  const output = { t, m, net, grid, rows }
  const fn = dir + '/' + t + '.json.gz'
  writeFileSync(fn + '.tmp', gzipSync(JSON.stringify(output), { level: 1 }))
  renameSync(fn + '.tmp', fn)
  console.log(id, t, ((performance.now() - t0) / 1000).toFixed(2), sim.cells.length, m.peakOverlap)
  if (t >= +duration) break
  const delta = legacy && F === M && condition === 'base' && t >= 320 && t < 360 ? 1 : 10
  for (let j = 0; j < (delta * 60) / sim.dt; j++) sim.step()
}
