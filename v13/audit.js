import { readFileSync, writeFileSync, existsSync, mkdirSync } from 'node:fs'
import { join } from 'node:path'
import { gunzipSync, gzipSync } from 'node:zlib'
import { createHash } from 'node:crypto'
import { deepStrictEqual, ok } from 'node:assert/strict'
import plan from './protocol.json' with { type: 'json' }
import { configure } from './engine.js'
import { check } from '../v12/engine.js'
import { compact } from '../v12/analysis.js'
import { replay } from '../v12/replay.js'
import { credit } from '../v10/credit.js'
import { csv } from '../atlas/data.js'
const [folder = 'v13/runs', out = 'v13/results', partial = ''] = process.argv.slice(2)
mkdirSync(out, { recursive: true })
const all = {},
  summary = [],
  series = [],
  passage = [],
  follows = [],
  assays = [],
  comparisons = [],
  verification = []
const archive = {},
  ref = {}
const pct = (a, b) => (b ? a / b : null)
const average = (x) => x.reduce((a, b) => a + b, 0) / x.length
function median(x) {
  if (!x.length) return null
  const y = x.slice().sort((a, b) => a - b)
  return 0.5 * (y[(y.length - 1) >> 1] + y[y.length >> 1])
}
const hash = (x) => createHash('sha256').update(x).digest('hex')
const table = (k, rows) => {
  if (rows.length)
    writeFileSync(
      join(out, k + '.csv'),
      csv([Object.keys(rows[0]), ...rows.map((a) => Object.values(a))]),
    )
}
for (const arm of [...Object.keys(plan.main), ...Object.keys(plan.controls)])
  for (const F of arm in plan.main ? plan.banks : [301]) {
    const key = arm + '-' + F
    const path = join(folder, key + '.json.gz')
    if (partial && !existsSync(path)) continue
    const blob = readFileSync(path)
    const run = JSON.parse(gunzipSync(blob))
    const { rows, tracking: track, cfg, snapshots, geometry } = run
    deepStrictEqual(
      cfg,
      configure({ ...plan.base, F, ...(plan.main[arm] || plan.controls[arm]) }).opt,
    )
    ok(
      run.arm === arm &&
        rows.length === cfg.hours * 6 + 1 &&
        snapshots.length === cfg.hours / 6 + 1,
    )
    const end = rows.at(-1)
    const init = rows[0]
    for (const row of rows) check(row, init)
    const id = { key, arm, F }
    const frames = replay(run)
    for (const [i, f] of snapshots.entries()) {
      const x = rows[f.minute / 10]
      ok(frames[i].verified && f.rows.length === x.T + x.B && f.details.length === f.rows.length)
      ok(new Set(f.rows.map((a) => a[0])).size === f.rows.length)
      const segments = new Set([0])
      for (const e of f.sprouts) {
        ok(segments.has(e.parent))
        segments.add(e.id)
      }
      ok(x.grown - x.pruned === f.sprouts.length)
    }
    const pre = hash(JSON.stringify(rows.slice(0, plan.base.start * 6 + 1)))
    if (arm === 'rest' || arm === 'earlyRest') ref[F] = { pre, rows }
    if (arm === 'pulse' || arm === 'earlyPulse') {
      ok(pre === ref[F].pre, 'Pre-pulse control mismatch')
      const diffs = rows.map((r, i) => r.volume - ref[F].rows[i].volume)
      const peak = Math.max(...diffs)
      comparisons.push({
        ...id,
        volume_pp: 100 * peak,
        peak_h: diffs.indexOf(peak) / 6,
        area_pp: 100 * Math.max(...rows.map((r, i) => r.lymph - ref[F].rows[i].lymph)),
        end_volume_pp: 100 * diffs.at(-1),
      })
    }
    verification.push({
      ...id,
      sha256: hash(blob),
      pre,
      samples: rows.length,
      frames: snapshots.length,
      fluid: Math.max(...rows.map((r) => r.fluidError)),
      solute: end.soluteResidual,
    })
    for (const r of rows) if (r.minute % 60 === 0) series.push({ ...id, ...r })
    const s = {
      ...id,
      ...compact(rows),
      ifz0: init.ifz,
      border0: init.border,
      GC0: init.GCB,
      Tfh0: init.Tfh,
    }
    for (const k of [
      'ifz',
      'border',
      'GCB',
      'Tfh',
      'plasma',
      'grown',
      'pruned',
      'tipSegments',
      'gcBorn',
      'tfhBorn',
      'selected',
      'rejected',
      'plasmaBorn',
      'linkedContacts',
      'meanGcAffinity',
      'mean_antigen',
    ]) {
      s['end_' + k] = end[k]
      s['peak_' + k] = Math.max(...rows.map((r) => r[k]))
    }
    for (const k of ['T', 'B']) {
      s['returnFraction' + k] = pct(end['returned' + k], end['admit' + k])
      s['nextFraction' + k] = pct(
        end['nextHere' + k],
        end['nextHere' + k] + end['nextElsewhere' + k],
      )
    }
    summary.push(s)
    const byGroup = {}
    for (const t of ['CD4', 'CD8', 'B', 'T']) {
      const select = (k) => (t === 'T' ? k !== 'B' : k === t)
      const pool = Object.entries(track.stats)
        .filter(([k]) => select(k))
        .map(([, x]) => x)
      const total = (k) => pool.reduce((n, a) => n + a[k], 0)
      const stays = track.visits.filter((v) => select(v[0]))
      ok(stays.length === total('entered'))
      const wait = track.wait.filter((w) => select(w[0])).map((w) => w[1])
      const touches = stays.filter((v) => v[4] != null)
      const exits = stays.filter((v) => v[5] === 'exit')
      ok(wait.length === stays.length && exits.every((v) => v[4] != null))
      // Fixed follow-up for first contact, with deaths retained in the denominator.
      const cohort = stays.filter((v) => v[2] <= end.minute - 1440)
      const hit = (k) =>
        pct(cohort.filter((v) => v[4] != null && v[4] - v[2] <= k).length, cohort.length)
      const next = total('nextHere') + total('nextElsewhere')
      const line = {
        ...id,
        lineage: t,
        offers: total('offered'),
        arrests: total('arrested'),
        admitted: total('entered'),
        passage: pct(total('entered'), total('offered')),
        arrestToEntryMin: median(wait),
        reentry: total('returned'),
        repeat: pct(total('returned'), stays.length),
        direct: total('direct'),
        otherLN: total('viaNode'),
        spleen: total('viaSpleen'),
        resolvedNext: next,
        next: pct(total('direct'), next),
        exits: total('exit'),
        deaths: total('death'),
        contact: touches.length,
        contactMedianMin: median(touches.map((v) => v[4] - v[2])),
        exitedMedianH: median(exits.map((v) => (v[3] - v[2]) / 60)),
        cohort24: cohort.length,
        hit5: hit(5),
        hit30: hit(30),
        hit60: hit(60),
        hit360: hit(360),
        hit1440: hit(1440),
      }
      passage.push(line)
      byGroup[t] = line
      for (const horizon of [6, 24, 48, 72]) {
        const eligible = track.cohort.filter(
          (a) => select(a[1]) && a[2] + horizon * 60 <= end.minute,
        )
        const back = eligible.filter((a) => a[3] !== null && a[3] - a[2] <= horizon * 60)
        follows.push({
          ...id,
          lineage: t,
          horizon,
          n: eligible.length,
          returned: back.length,
          fraction: pct(back.length, eligible.length),
        })
      }
      if ((arm === 'rest' || arm === 'earlyRest') && t !== 'T') {
        // Match the two-hour recruitment window in Druzd et al. Follow only those IDs through the same visit.
        for (let h = 24; h + 26 <= cfg.hours; h += 24) {
          const block = 60 * (h + 2)
          const group = stays.filter((v) => v[2] > h * 60 && v[2] <= block && v[3] > block)
          const follow = group.map((v) => (v[3] - block) / 60).sort((a, b) => a - b)
          const half = follow[Math.ceil(follow.length / 2) - 1]
          const keep = (k) => pct(follow.filter((x) => x > k).length, follow.length)
          assays.push({
            ...id,
            lineage: t,
            startHour: h,
            n: group.length,
            halfLife_h: half > 24 ? null : half,
            remaining6: keep(6),
            remaining12: keep(12),
            remaining24: keep(24),
            ZT5_h: t === 'B' ? 13.5 : 9,
            ZT13_h: t === 'B' ? 16 : 12,
          })
        }
      }
    }
    if (F === 301 && ['rest', 'pulse', 'experienced', 'earlyRest', 'earlyPulse'].includes(arm)) {
      const frames = snapshots.filter((f) =>
        [0, 6, 24, 30, 36, 48, 72, 120, 168].includes(f.minute / 60),
      )
      const pack = {
        version: 13,
        arm,
        cfg,
        credit,
        geometry,
        markers: run.markers,
        snapshots: frames,
        rows,
        byGroup,
      }
      archive['v13-' + key] = gzipSync(JSON.stringify(pack), { level: 4 }).toString('base64')
    }
    console.log(key, s.T, s.B, s.stable, s.persistent, s.peak_Tfh, s.peak_GCB, s.peak_plasma)
  }
table('summary', summary)
table('hourly', series)
table('traffic', passage)
table('revisit', follows)
table('retention', assays)
table('checks', verification)
table('challenge', comparisons)
writeFileSync(join(out, 'study.json'), JSON.stringify({ credit, archive, summary }))
writeFileSync(join(out, 'CREDIT.txt'), credit + '\n')
