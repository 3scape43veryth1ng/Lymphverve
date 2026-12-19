import { readFileSync, readdirSync, writeFileSync, mkdirSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { join } from 'node:path'
import { csv } from '../atlas/data.js'
import { Random } from '../mouse/simulation.js'
import { screen } from './screen.js'
import { zones } from './zones.js'
import protocol from './protocol.json' with { type: 'json' }
import { credit } from '../v10/credit.js'

const [folder = 'v11/runs', out = 'v11/results', reference] = process.argv.slice(2)
const summary = [],
  hourly = [],
  rounds = [],
  keys = new Set(),
  archive = []
function legacyOffers(run) {
  const c = run.cfg
  let count = 0
  for (let t = c.interval; t <= run.records.at(-1).time_s; t += c.interval) {
    const r = new Random((c.trafficSeed ?? c.seed) ^ Math.imul(t, 262147))
    count += Math.floor(run.initial.N * c.traffic * c.entry * 0.000043 * c.interval + r.next())
  }
  return count
}
function analyze(run, expected, name) {
  const { cfg, records, samples } = run
  const id = { version: expected ? 11 : 10, F: cfg.bankF, P: cfg.bankP, M: cfg.motionSeed }
  const { F, P, M } = id
  if (
    !!cfg.homeostasis !== expected ||
    cfg.antigen !== 0 ||
    cfg.mode !== 'emergence' ||
    cfg.length !== 252 ||
    cfg.evidence !== 'baseline' ||
    (cfg.trafficSeed ?? cfg.seed) !== protocol.trafficSeed ||
    cfg.entry !== 1 ||
    cfg.exit !== 1 ||
    cfg.traffic !== 1 ||
    !protocol.F.includes(F) ||
    !protocol.P.includes(P) ||
    !protocol.M.includes(M) ||
    name !== 'emergence-baseline-' + [F, P, M].join('-') + '.json.gz'
  )
    throw Error('Unexpected experiment')
  const result = screen(records)
  if (samples.length !== 7) throw Error('Missing hourly observation')
  for (const [j, snap] of samples.entries()) {
    const obs = records[j * 6]
    if (snap.time !== obs.time_s) throw Error('Missing snapshot')
    const stats = zones(snap, obs, records[0])
    hourly.push({ ...id, hour: j, ...stats })
  }
  for (const r of records)
    rounds.push({
      ...id,
      time_s: r.time_s,
      N: r.N,
      T: r.T,
      B: r.B,
      volume: r.volume,
      entered: r.entered,
      exited: r.exited,
      tissue70_minutes: r.tissue70_minutes,
      all70_minutes: r.all70_minutes,
      within20_pp: r.within20_pp,
      fdc: r.fdc,
    })
  const last = records.at(-1)
  const offered = expected ? last.offered : legacyOffers(run)
  const row = {
    ...id,
    ...result,
    offered,
    N: last.N,
    T: last.T,
    B: last.B,
    volume: last.volume,
    entered: last.entered,
    exited: last.exited,
    floor_min: (records.find((r) => r.volume <= 0.99 ** 3 + 1e-10)?.time_s ?? NaN) / 60,
    throughput_hours_T: expected && last.exitedT ? last.personT / (3600 * last.exitedT) : null,
    throughput_hours_B: expected && last.exitedB ? last.personB / (3600 * last.exitedB) : null,
    ...Object.fromEntries([protocol.primary, ...protocol.secondary].map((k) => [k, last[k]])),
  }
  if (Number.isNaN(row.floor_min)) row.floor_min = null
  summary.push(row)
  archive.push({
    ...row,
    zoning: hourly
      .slice(-7)
      .map((r) => [r.inner_B, r.outer_B, r.B_components, r.T_components, r.FDC_total]),
    series: records.map((r) => [
      r.N,
      r.T,
      r.B,
      r.volume,
      r.entered,
      r.exited,
      r.tissue70_minutes,
      r.all70_minutes,
    ]),
  })
}
const read = (path) => JSON.parse(gunzipSync(readFileSync(path)))
for (const name of readdirSync(folder)
  .filter((v) => /^emergence-baseline-\d+-\d+-\d+\.json\.gz$/.test(v))
  .sort()) {
  const run = read(join(folder, name))
  if (reference) {
    const old = read(join(reference, name))
    for (const k of ['graph', 'positions', 'motion'])
      if (old.hashes[k] !== run.hashes[k]) throw Error('Different initial ' + k)
    const { homeostasis, ...same } = run.cfg
    if (JSON.stringify(old.cfg) !== JSON.stringify(same)) throw Error('Unmatched configuration')
    analyze(old, false, name)
  }
  analyze(run, true, name)
  keys.add(name)
}
if (keys.size !== protocol.F.length * protocol.P.length * protocol.M.length)
  throw Error('Incomplete crossed grid')
mkdirSync(out, { recursive: true })
for (const [name, rows] of [
  ['screen', summary],
  ['zoning', hourly],
  ['budget', rounds],
]) {
  writeFileSync(join(out, name + '.csv'), csv([Object.keys(rows[0]), ...rows.map(Object.values)]))
}
writeFileSync(join(out, 'balance.json'), JSON.stringify({ credit, protocol, archive }))
writeFileSync(join(out, 'CREDIT.txt'), credit + '\n')
console.table(
  summary.map(({ version, F, P, M, balance, pair, joint, N, entered, exited }) => ({
    version,
    F,
    P,
    M,
    balance,
    pair,
    joint,
    N,
    entered,
    exited,
  })),
)
