import { credit } from './credit.js'
import { createHash } from 'node:crypto'
import { writeFileSync, mkdirSync, readFileSync } from 'node:fs'
import { join } from 'node:path'
import { gzipSync } from 'node:zlib'
import { model } from './engine.js'
import { sample } from '../organ/observer.js'
const [F, P, M, minutes = 360, folder = 'v10/local', scenario = 'baseline', inputFile] =
  process.argv.slice(2)
const args = inputFile ? JSON.parse(readFileSync(inputFile, 'utf8')) : {}
const cfg = { seed: 301, ...args.cfg, bankF: +F, bankP: +P, motionSeed: +M, evidence: scenario }
if (!Number.isInteger(+minutes) || minutes < 0 || minutes % 10)
  throw Error('Duration must be a multiple of ten minutes')
const mode = cfg.mode ?? 'emergence'
const conditioning = mode === 'twin' ? (await import('./spatial.js')).condition(args.spatial) : null
const sim = model(cfg, args.atlas, args.ref, args.extension, conditioning, args.forecast)
mkdirSync(folder, { recursive: true })
const prefix = join(folder, [mode, scenario, F, P, M].join('-'))
const hash = (data) => createHash('sha256').update(JSON.stringify(data)).digest('hex')
const xyz = (a) => [a.x, a.y, a.z]
const hashes = {
  graph: hash([sim.nodes.map(xyz), sim.edges.map((e) => [e.i, e.j, e.rest])]),
  positions: hash(sim.cells.filter((a) => a.t !== 4).map((a) => [a.uid, a.t, ...xyz(a)])),
  motion: hash(sim.cells.map((a) => [a.u, a.v, a.w, a.rand.seed, a.rand.spare])),
  input: hash(args),
}
const records = [],
  samples = []
let all, tissue
const observe = () => {
  const stat = sim.metrics()
  if (!Object.values(stat).every(Number.isFinite)) throw Error('Nonfinite state')
  all = sample(sim, all)
  tissue = sample(sim, tissue, true)
  const row = { ...stat, F: +F, P: +P, M: +M, fdc: sim.nodes.filter((a) => a.fdc >= 0.5).length }
  for (const [id, x] of [
    ['all', all],
    ['tissue', tissue],
  ])
    x?.measures.forEach((stats, i) => {
      for (const [key, v] of Object.entries(stats)) row[id + (65 + 5 * i) + '_' + key] = v
    })
  records.push(row)
  if (sim.time % 3600 === 0 || sim.time === minutes * 60) {
    const rows = sim.cells.map((a) => [
      a.uid,
      a.t,
      ...xyz(a).map((v) => +(v * sim.scale).toFixed(3)),
      a.speed * 60,
      a.fdc,
      a.erk,
      a.akt,
      a.nfk,
      a.state.activation,
      a.state.protein.Differentiation,
    ])
    samples.push({ time: sim.time, scale: sim.scale, rows })
    writeFileSync(
      prefix + '.csv',
      [Object.keys(row), ...records.map(Object.values)].map((v) => v.join(',')).join('\n') + '\n',
    )
    console.log(prefix, sim.time / 60, row.tissue70_minutes, row.fdc)
  }
}
observe()
while (sim.time < minutes * 60) {
  sim.step()
  if (sim.time % 600 === 0) observe()
}
writeFileSync(
  prefix + '.json.gz',
  gzipSync(
    JSON.stringify({
      credit,
      cfg: sim.cfg,
      initial: sim.initial,
      hashes,
      records,
      samples,
      registry: sim.coupling.registry.audit,
      reference: conditioning?.label,
    }),
  ),
)
