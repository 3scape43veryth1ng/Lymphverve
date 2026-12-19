import { LocalNode, paths } from './model.js'
import { groups, cells, s, observed } from '../v14/model.js'
import { csv } from '../atlas/data.js'
import { credit } from '../v10/credit.js'
import fs from 'node:fs'
const root = process.argv[2] ?? 'private/v15'
const output = process.argv[3] ?? root
const free = process.argv.includes('--free')
const whole = free || process.argv.includes('--whole')
fs.mkdirSync(output, { recursive: true })
const { cells: reference } = JSON.parse(fs.readFileSync(root + '/payload.json'))
function corr(x, y) {
  const n = x.length,
    mean = (a) => a.reduce((s, t) => s + t, 0) / n
  const mx = mean(x),
    my = mean(y)
  let a = 0,
    b = 0,
    c = 0
  for (let i = 0; i < n; i++) {
    const u = x[i] - mx,
      v = y[i] - my
    a += u * u
    b += v * v
    c += u * v
  }
  return a * b ? c / Math.sqrt(a * b) : null
}
function snapshot(m) {
  let b = new Float64Array(s.xy.length),
    t = b.slice(),
    modeled = 0,
    shift = 0,
    proxy = 0,
    alive = 0
  for (let h = 0; h < m.rows.length; h++) {
    if (!m.alive[h]) continue
    alive++
    if (m.rna[h] >= 0) proxy++
    if (Number.isFinite(m.statePosition[h])) {
      modeled++
      shift += Math.abs(m.statePosition[h] - m.profile(h).pt)
    }
    if (m.g[h] === 0 || m.g[h] === 5) b[m.spot[h]]++
    else if (m.g[h] >= 1 && m.g[h] <= 4) t[m.spot[h]]++
  }
  const gc = new Float64Array(s.xy.length)
  if (free)
    for (let h = 0; h < m.rows.length; h++)
      if (m.alive[h] && m.g[h] === 0 && (m.profile(h)?.state ?? m.data.states[m.type[h]]) === 'GC')
        gc[m.spot[h]]++
  const c = m.counters
  const error = m.initial + c.entered - c.exited - c.deaths - m.active
  if (Math.abs(m.tracer.reduce((v, a) => v + a, 0) + m.mesh.lost - 1) > 1e-9)
    throw Error('Tracer imbalance')
  if (
    error ||
    m.density.reduce((v, a) => v + a, 0) !== alive ||
    alive !== m.active ||
    m.counts.reduce((a, b) => a + b, 0) !== m.active
  )
    throw Error('Population imbalance')
  return [
    m.minute,
    m.active,
    c.entered,
    c.exited,
    c.deaths,
    error,
    ...c.byPath.slice(1),
    c.contacts,
    c.blocked,
    proxy,
    modeled,
    modeled ? shift / modeled : null,
    corr(
      b.map((x, i) => x / (m.density[i] || 1)),
      observed.B,
    ),
    corr(
      t.map((x, i) => x / (m.density[i] || 1)),
      observed.T,
    ),
    m.domain.edges.length - m.mesh.inactive,
    m.mesh.renewed,
    m.mesh.retired,
    m.mesh.changes,
    m.mesh.strain.reduce((a, b) => a + b, 0) / s.xy.length,
    Math.max(...m.mesh.displacement[0].map(Math.abs)),
    m.tracer.reduce((a, b) => a + b, 0),
    m.mesh.lost,
    m.entryScale,
    ...(free
      ? [
          m.volumeRatio,
          m.scale,
          8.64 * m.scale,
          m.stressBulk,
          m.mesh.perfusion,
          gc.reduce((v, a) => v + a, 0),
          corr(
            gc.map((x, i) => x / (m.density[i] || 1)),
            observed.GC,
          ),
          ...[...m.fields, m.il7].map((f) => f.reduce((a, b) => a + b, 0) / f.length),
        ]
      : []),
  ]
}
const header = [
  'condition',
  'seed',
  'minute',
  'resident',
  'in',
  'out',
  'loss',
  'balance',
  ...paths.slice(1),
  'contacts',
  'blocked_attempts',
  'profile_linked',
  'with_pt',
  'mean_abs_pt_shift',
  'B_fraction_r',
  'T_fraction_r',
  'active_links',
  'reinforced',
  'retired',
  'mean_link_change',
  'mean_strain',
  'max_abs_x_um',
  'tracer',
  'tracer_removed',
  'HEV_multiplier',
  ...(free
    ? [
        'relative_volume',
        'linear_scale',
        'major_length_mm',
        'bulk_stress',
        'perfusion_factor',
        'GC_like',
        'GC_fraction_r',
        'mean_CXCL13',
        'mean_CCL19',
        'mean_CCL21',
        'mean_CXCL12',
        'mean_BAFF',
        'mean_IL7',
      ]
    : []),
]
const runs = [header],
  classes = [['condition', 'seed', 'group', 'initial', 'entries', 'exits', 'losses', 'final']]
const factors = free
  ? [
      ['open', {}],
      ['measured only', { measured: true }],
      ['rigid capsule', { compliant: false }],
      ['mixed start', { mixed: true }],
      ['closed', { open: false }],
      ['contact cue', { stimulation: 1 }],
      ['low supply', { inflow: 0.2 }],
    ]
  : [
      ['open', {}],
      ['closed', { open: false }],
      ['fixed mesh', { dynamic: false }],
      ['low supply', { inflow: 0.5 }],
      ['high supply', { inflow: 2 }],
      ['contact cue', { stimulation: 1 }],
      ['measured only', { measured: true }],
      ['static HEV', { responsive: false }],
      ['no RNA proxies', { reference: null }],
      ['mixed start', { mixed: true }],
      ['no advection', { rate: 0 }],
    ]
const focus = process.argv.find((s) => s.startsWith('--seed='))
for (const seed of focus ? [Number(focus.split('=')[1])] : [301, 302, 303]) {
  for (const [name, settings] of factors) {
    const m = new LocalNode(settings.measured ? reference : cells, {
      whole,
      free,
      seed,
      reference,
      ...settings,
    })
    const before = m.counts.slice()
    m.pulse(1170)
    for (const minute of [0, 60, 180, 360]) {
      m.advance(minute - m.minute)
      runs.push([name, seed, ...snapshot(m)])
    }
    for (let g = 0; g < groups.length; g++)
      classes.push([name, seed, groups[g], before[g], ...m.counters.byGroup[g], m.counts[g]])
    if (name === 'open' && seed === 301)
      fs.writeFileSync(
        output + '/events-301.csv',
        csv([['minute', 'agent', 'event', 'route', 'group', 'spot', 'record'], ...m.log]),
      )
    console.log(seed, name, m.active, m.counters.entered, m.counters.exited, m.counters.deaths)
  }
}
fs.writeFileSync(output + '/runs.csv', csv(runs))
fs.writeFileSync(output + '/groups.csv', csv(classes))
fs.writeFileSync(
  output + '/validation.txt',
  credit +
    (free ? '\nInitial priors released. GC-like includes reference templates.' : '') +
    (whole ? '\nWhole-node volume with transferred spatial priors.' : '\nSection geometry.') +
    '\nSimulated counts. Entrance routes are hypotheses. One section used across seeds.\n',
)
