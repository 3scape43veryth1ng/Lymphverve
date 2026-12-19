import { readFileSync, writeFileSync, mkdirSync } from 'node:fs'
import { join } from 'node:path'
import { gunzipSync } from 'node:zlib'
import { compact } from './analysis.js'
import { check, config } from './engine.js'
import { credit } from '../v10/credit.js'
import { csv } from '../atlas/data.js'
import protocol from './protocol.json' with { type: 'json' }
const [src = 'v12/extra-runs', base = 'v12/runs', out = 'v12/results'] = process.argv.slice(2)
mkdirSync(out, { recursive: true })
const table = (name, rows) =>
  writeFileSync(
    join(out, name + '.csv'),
    csv([Object.keys(rows[0]), ...rows.map((a) => Object.values(a))]),
  )
const load = (dir, name) => JSON.parse(gunzipSync(readFileSync(join(dir, name + '.json.gz'))))
const rows = [],
  days = []
for (const F of protocol.F) {
  const reference = load(base, 'rest-' + F + '-0')
  for (const [arm, k] of [
    ['rest', {}],
    ['extend', { hours: 336 }],
    ['lowEntry', { entry: 0.8 }],
    ['highEntry', { entry: 1.2 }],
  ]) {
    const key = [arm, F, 0].join('-')
    const result = arm === 'rest' ? reference : load(src, key)
    const expected = config({ F, P: 301, ...protocol.streams[0], hours: protocol.hours, ...k })
    if (
      JSON.stringify(result.cfg) !== JSON.stringify(expected) ||
      result.rows.length !== expected.hours * 6 + 1 ||
      result.credit !== credit ||
      result.arm !== arm
    )
      throw Error('Protocol mismatch ' + key)
    const r = result.rows
    for (const [i, a] of r.entries()) {
      check(a, r[0])
      if (
        arm === 'extend' &&
        i < reference.rows.length &&
        JSON.stringify(a) !== JSON.stringify(reference.rows[i])
      )
        throw Error('Extension diverges from original run')
    }
    const id = { key, F, arm, entry: result.cfg.entry }
    const mean = (d, k) => d.reduce((s, a) => s + a[k], 0) / d.length
    for (let day = 1; day <= result.cfg.hours / 24; day++) {
      const window = r.slice((day - 1) * 144 + 1, day * 144 + 1)
      days.push({
        ...id,
        day,
        ...Object.fromEntries(
          ['N', 'T', 'B', 'volume', 'lymph', 'bloodT', 'bloodB', 'tissue70_candidates'].map((k) => [
            k,
            mean(window, k),
          ]),
        ),
      })
    }
    const dayChange = (k) => (mean(r.slice(-144), k) - mean(r.slice(-288, -144), k)) / r[0][k]
    rows.push({ ...id, ...compact(r), Tday: dayChange('T'), Bday: dayChange('B') })
  }
}
table('followup', rows)
table('daily', days)
console.table(
  rows.map(({ key, T, B, stable, joint, tissue70_hours }) => ({
    key,
    T,
    B,
    stable,
    joint,
    tissue70_hours,
  })),
)
