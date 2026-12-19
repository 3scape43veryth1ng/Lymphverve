import { replay } from './replay.js'
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs'
import { join } from 'node:path'
import { gunzipSync, gzipSync } from 'node:zlib'
import { createHash } from 'node:crypto'
import { check, config } from './engine.js'
import { compact } from './analysis.js'
import { credit } from '../v10/credit.js'
import { csv } from '../atlas/data.js'
import protocol from './protocol.json' with { type: 'json' }
import { radius2 } from '../organ/anatomy.js'
const [src = 'v12/runs', out = 'v12/results'] = process.argv.slice(2)
mkdirSync(out, { recursive: true })
const table = (name, rows) =>
  writeFileSync(
    join(out, name + '.csv'),
    csv([Object.keys(rows[0]), ...rows.map((a) => Object.values(a))]),
  )
const hash = (data) => createHash('sha256').update(JSON.stringify(data)).digest('hex')
const frames = [],
  summary = [],
  hourly = [],
  checks = [],
  comparison = [],
  archive = {},
  baseline = new Map(),
  banks = new Map(),
  positions = new Map()
const arms = {
  rest: {},
  mixed: { pattern: 'mixed' },
  pulse: protocol.challenge,
  ...protocol.controls,
}
for (const [arm, params] of Object.entries(arms)) {
  for (const stream of arm === 'rest' ? [0, 1] : [0])
    for (const F of Object.hasOwn(protocol.controls, arm) ? [301] : protocol.F) {
      const key = [arm, F, stream].join('-')
      const file = readFileSync(join(src, key + '.json.gz'))
      const r = JSON.parse(gunzipSync(file))
      const { cfg, rows, snapshots, geometry } = r
      const expected = config({
        F,
        P: 301,
        ...protocol.streams[stream],
        hours: protocol.hours,
        ...params,
      })
      if (
        hash(cfg) !== hash(expected) ||
        rows.length !== cfg.hours * 6 + 1 ||
        r.credit !== credit ||
        arm !== r.arm ||
        stream !== r.stream
      )
        throw Error('Protocol mismatch ' + key)
      const id = { key, arm, F, stream }
      if (arm === 'rest' && !stream) baseline.set(F, rows)
      const ref = baseline.get(F)
      if (snapshots.length !== 1 + cfg.hours / protocol.frameHours) throw Error('Missing frames')
      const graph = hash([geometry.nodes, geometry.edges])
      const init = hash(
        snapshots[0].rows.map((a) => [a[0], a[1], ...geometry.slots[a[2]].slice(0, 3)]),
      )
      if (banks.has(F) && banks.get(F) !== graph) throw Error('Graph changed')
      if (positions.has(cfg.pattern) && positions.get(cfg.pattern) !== init)
        throw Error('Placement changed')
      banks.set(F, graph)
      positions.set(cfg.pattern, init)
      const reference = baseline.get(F)
      for (const [i, row] of rows.entries()) {
        check(row, rows[0])
        if (!cfg.dose && (row.divisionsT || row.divisionsB || row.activeT || row.activeB))
          throw Error('Antigen-free activation')
        if (arm === 'pulse' && row.minute <= cfg.start * 60 && hash(row) !== hash(reference[i]))
          throw Error('Before-pulse divergence')
        if (i % 6 === 0) hourly.push({ ...id, ...row })
      }
      for (const [i, frame] of snapshots.entries()) {
        const row = rows[frame.minute / 10]
        if (
          frame.minute !== i * protocol.frameHours * 60 ||
          row.T + row.B !== frame.rows.length ||
          row.B !== frame.rows.filter((a) => a[1]).length ||
          new Set(frame.rows.map((a) => a[0])).size !== frame.rows.length ||
          new Set(frame.rows.map((a) => a[2])).size !== frame.rows.length
        )
          throw Error('Invalid frame')
        for (const a of frame.rows) {
          const [x, y, z] = geometry.slots[a[2]]
          if (
            radius2(x / 0.36, y / 0.36, z / 0.36) > 0.896 ** 2 ||
            a.slice(8).some((x) => !Number.isFinite(x) || x < 0 || x > 1)
          )
            throw Error('Outside tissue or marker range')
        }
      }
      for (const entry of replay(r)) frames.push({ ...id, ...entry })
      summary.push({ ...id, ...compact(rows) })
      checks.push({
        ...id,
        graph,
        init,
        samples: rows.length,
        frames: snapshots.length,
        maxFluidError: Math.max(...rows.map((r) => r.fluidError)),
        sha256: createHash('sha256').update(file).digest('hex'),
      })
      if (arm === 'pulse') {
        const peak = (fn) =>
          rows
            .map((a, i) => [fn(a, ref[i]), a.minute / 60])
            .filter((a) => a[1] > cfg.start)
            .sort((a, b) => b[0] - a[0])[0]
        const [v, at] = peak((a, b) => a.volume - b.volume)
        const [d, dt] = peak((a, b) => a.lymph - b.lymph)
        comparison.push({
          ...id,
          maxVolumeDiff: v,
          hourVolume: at,
          maxSinusDiff: d,
          hourSinus: dt,
          endVolumeDiff: rows.at(-1).volume - ref.at(-1).volume,
          endSinusDiff: rows.at(-1).lymph - ref.at(-1).lymph,
        })
      }
      // Smaller in-browser recordings. All frames, cells and original precision stay in the raw archive.
      if (!stream && ['rest', 'mixed', 'pulse'].includes(arm)) {
        const filtered = snapshots.filter((f) =>
          [0, 6, 12, 24, 30, 36, 48, 72, 96, 120, 144, 168].includes(f.minute / 60),
        )
        archive[key] = gzipSync(JSON.stringify({ ...r, snapshots: filtered }), {
          level: 5,
        }).toString('base64')
      }
    }
}
if (new Set(banks.values()).size !== protocol.F.length || new Set(positions.values()).size !== 2)
  throw Error('Missing independent templates')
table('frames', frames)
table('summary', summary)
table('hourly', hourly)
table('checks', checks)
table('paired-pulse', comparison)
writeFileSync(join(out, 'study.json'), JSON.stringify({ credit, summary, archive }))
writeFileSync(join(out, 'CREDIT.txt'), credit + '\n')
console.table(
  summary.map(({ key, T, B, joint, persistent, stable, tissue70_hours }) => ({
    key,
    T,
    B,
    stable,
    persistent,
    joint,
    tissue70_hours,
  })),
)
