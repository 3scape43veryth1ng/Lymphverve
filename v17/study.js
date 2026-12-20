// Run "node v17/study.js 301 full 10080" from the repository root.
import fs from 'node:fs'
import { gzipSync } from 'node:zlib'
import { cells, groups, validate } from '../v14/model.js'
import { LocalNode } from '../v15/model.js'
import { score } from '../v15/readout.js'
import { lineages } from '../v16/traffic.js'
import { credit } from '../v10/credit.js'
const [seedString = '301', arm = 'full', length = '10080', folder = 'v17/results'] =
  process.argv.slice(2)
const seed = Number(seedString),
  minutes = Number(length)
const arms = {
  full: {},
  v16: { physiology: false },
  lowBlood: { blood: 1300 },
  highBlood: { blood: 3500 },
  halfArea: { area: 0.5 },
  doubleFlow: { bloodFlow: 2 },
  doubleNetwork: { parallel: 64 },
  sparse: { parallel: 1 },
  noS2: { s1pr2: 0 },
  noHelp: { tfh: 0 },
  noSubtypes: { stromal: false },
  residual: { depot: 1 },
  combined: { parallel: 64, depot: 1 },
  noBlood: { blood: 0 },
}
if (
  !Object.hasOwn(arms, arm) ||
  !Number.isSafeInteger(minutes) ||
  minutes < 0 ||
  !Number.isSafeInteger(seed)
)
  throw Error('Invalid experiment')
// A fifth argument enables the v18 experiment. Never fall back to proxies for that cohort.
const cohortPath = process.argv[6]
const direct = cohortPath ? validate(JSON.parse(fs.readFileSync(cohortPath))) : null
if (cohortPath !== undefined && !direct?.direct)
  throw Error('A verified one-row-per-cell cohort is required')
const reference = direct ? null : JSON.parse(fs.readFileSync('private/v15/payload.json')).cells
const m = new LocalNode(direct ?? cells, {
  whole: true,
  free: true,
  traffic: true,
  physiology: true,
  reference,
  recordEvents: false,
  seed,
  ...arms[arm],
})
m.pulse(1170)
const dest = folder + '/' + arm + '-' + seed
fs.mkdirSync(dest, { recursive: true })
const total = (a) => a.reduce((x, y) => x + y, 0)
const baseline = m.counts.slice()
function save(name, data) {
  fs.writeFileSync(dest + '/' + name + '.json.gz', gzipSync(JSON.stringify(data)))
}
function snapshot() {
  const c = m.counters,
    x = score(m)
  const n = m.domain.xy.length,
    b = new Uint32Array(n),
    t = new Uint32Array(n),
    gc = new Uint32Array(n)
  const unique = new Set()
  let tfr = 0,
    fdc = 0,
    frc = 0,
    ordered = 0,
    linked = 0
  let tfh = 0,
    probing = 0,
    lumen = 0
  for (let h = 0; h < m.rows.length; h++)
    if (m.alive[h]) {
      if (direct) {
        const id = m.rna[h]
        if (h < m.initial) {
          if (id !== m.rows[h] || id < 0 || unique.has(id)) throw Error('RNA substitution or reuse')
          unique.add(id)
          const a = m.profile(h)
          if (a.pt != null) {
            ordered++
            if (!Number.isFinite(m.statePosition[h])) throw Error('Invalid trajectory')
            if (m.pred[h] >= 0) linked++
          }
          if (a.state === 'Tfr') tfr++
          if (a.state === 'FDC') fdc++
          if (['FRC', 'TRC', 'MRC', 'CRC', 'PRC'].includes(a.state)) frc++
        } else if (m.rows[h] !== null || id !== -1 || m.pred[h] !== -1)
          throw Error('Modeled arrival has measured RNA')
      }
      probing += Number(m.stage[h] === 1)
      lumen += Number(m.stage[h] === 2)
      const i = m.spot[h],
        g = m.g[h]
      if (g === 0) {
        b[i]++
        if ((m.profile(h)?.state ?? m.data.states[m.type[h]]) === 'GC') gc[i]++
      }
      if (g >= 1 && g <= 4) t[i]++
      if (g === 1 && (m.profile(h)?.state ?? m.data.states[m.type[h]]) === 'Tfh') tfh++
    }
  const births = m.physiology?.divisions ?? 0
  const error = births + m.initial + c.entered - c.exited - c.deaths - m.active
  const tracerError = total(m.tracer) + m.mesh.lost - 1
  if (
    error ||
    total(m.density) !== m.active ||
    total(m.counts) !== m.active ||
    m.counts.some(
      (k, j) =>
        k !==
        (j === 0 ? births : 0) + baseline[j] + c.byGroup[j][0] - c.byGroup[j][1] - c.byGroup[j][2],
    ) ||
    !(Math.abs(tracerError) < 1e-8) ||
    !(m.volumeRatio > 0 && Number.isFinite(m.volumeRatio))
  )
    throw Error('Balance or volume failure')
  if (m.traffic) {
    const sumEvent = (k) => total(m.traffic.events.map((e) => e[k]))
    if (
      sumEvent('drained') !== c.exited ||
      sumEvent('arrested') !== c.entered - c.byPath[5] ||
      sumEvent('probes') - sumEvent('withdrawn') - sumEvent('crossed') !== probing ||
      sumEvent('crossed') - sumEvent('drained') - sumEvent('returned') !== lumen
    )
      throw Error('Portal accounting failure')
  }
  if (
    m.physiology &&
    m.traffic.events.some(
      (e, i) =>
        e.presented > m.physiology.delivered[i] || e.rolled > e.presented || e.arrested > e.rolled,
    )
  )
    throw Error('Blood balance failure')
  save(
    'map-' + m.minute,
    [b, t, gc, m.density].map((a) => Array.from(a)),
  )
  return {
    seed,
    arm,
    minute: m.minute,
    resident: m.active,
    ...(direct
      ? {
          sha256: direct.sha256,
          measured: unique.size,
          modeled: m.active - unique.size,
          ordered,
          linked,
          Tfr: tfr,
          FDC: fdc,
          FRC: frc,
        }
      : {}),
    births,
    phys: m.physiology?.report(),
    Tfh: tfh,
    volume: m.volumeRatio,
    entered: c.entered,
    HEV: c.entered - c.byPath[5],
    DCin: c.byPath[5],
    out: c.exited,
    loss: c.deaths,
    error,
    tracerError,
    probing,
    lumen,
    B: total(b),
    T: total(t),
    GC: total(gc),
    rBplasma: x.values[0],
    rT: x.values[1],
    rGC: x.values[2],
    events: m.traffic?.events,
    byGroup: c.byGroup,
    counts: m.counts,
    renewed: m.mesh.renewed,
    retired: m.mesh.retired,
    stress: m.stressBulk,
  }
}
fs.writeFileSync(dest + '/run.jsonl', '')
for (const end of [
  ...new Set([
    0,
    60,
    180,
    360,
    ...Array.from({ length: Math.floor(minutes / 360) }, (_, k) => (k + 1) * 360),
    minutes,
  ]),
].filter((t) => t <= minutes)) {
  m.advance(end - m.minute)
  const s = snapshot()
  fs.appendFileSync(dest + '/run.jsonl', JSON.stringify(s) + '\n')
  console.log(arm, seed, end, s.resident, s.out, s.GC, s.volume.toFixed(4))
}
if (!m.traffic) process.exit(0)
const cohort = []
for (let h = m.initial; h < m.rows.length; h++) {
  if (m.path[h] >= 5 || m.birth[h] > 1440) continue
  const last = m.end[h] < 0 ? minutes : m.end[h]
  cohort.push([
    m.g[h],
    m.birth[h],
    m.firstProbe[h] || null,
    last,
    m.alive[h] ? 'censored' : m.stage[h] === 2 ? 'drained' : 'loss',
  ])
}
save('cohort', {
  credit,
  groups,
  lineages,
  minutes,
  seed,
  arm,
  columns: ['group', 'HEVarrival', 'firstProbe', 'lastSeen', 'outcome'],
  cohort,
})
