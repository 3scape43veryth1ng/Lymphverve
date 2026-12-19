// Independent, read-only topology checks on hourly positions. Never used by the solver.
import { readdirSync, mkdirSync, readFileSync, writeFileSync } from 'node:fs'
import { join } from 'node:path'
import { gunzipSync } from 'node:zlib'
import { reader } from '../study/probes.js'
import { saddle } from '../study/scan.js'
import { maskPoints } from '../study/mask.js'
import { components } from '../boundary/assay.js'
import { createHash } from 'node:crypto'
import { pathToFileURL } from 'node:url'
import { model } from './engine.js'
import { grid8 as g } from '../organ/anatomy.js'
import { csv } from '../atlas/data.js'

const mean = (xs) => xs.reduce((x, y) => x + y, 0) / xs.length
const sd = (xs) => Math.sqrt(mean(xs.map((x) => (x - mean(xs)) ** 2)))
const key = (p) => [p.x, p.y, p.z].join(',')
const mode = (o, labels) => {
  o.labels.set(labels)
  o.samples()
  return components(o.points, 0.7)
}
// Keep the local-to-global B:T odds ratio of the 70% baseline cut fixed.
// This sensitivity check cannot modify motion or the primary time series.
export function adjustedThreshold(initial, current) {
  if (![initial.B, initial.T, current.B, current.T].every((x) => Number.isFinite(x) && x > 0))
    throw Error('Positive B and T counts are required')
  const numerator = 7 * current.B * initial.T
  return numerator / (numerator + 3 * current.T * initial.B)
}
export function topology(data, options = {}, adjustedCut = 0.7) {
  const whole = reader(data, options)
  const tissue = maskPoints(whole)
  const all = mode(whole, data.labels),
    core = mode(tissue, data.labels)
  const adjusted = components(tissue.points, adjustedCut)
  const adjustedAll = components(whole.points, adjustedCut)
  const ids = new Map(whole.points.map((p) => [key(p), p.id]))
  // Use identical reference cores in both masks. Do not re-select another
  // pair if the whole-support graph merges the two largest tissue cores.
  const seeds = components(tissue.points, 0.75).large.slice(0, 2)
  const mapped = seeds.map((v) => ({ ids: v.ids.map((i) => ids.get(key(tissue.points[i]))) }))
  const a = saddle(whole.points, mapped)?.fraction ?? null
  const b = saddle(tissue.points, seeds)?.fraction ?? null
  if (b !== null && (a === null || b > a))
    throw Error('A subset cannot increase maximin connectivity')
  const external =
    core.large.length < 2
      ? null
      : Number(
          new Set(core.large.slice(0, 2).map((v) => all.map[ids.get(key(tissue.points[v.ids[0]]))]))
            .size === 1,
        )
  return {
    adjusted_cut: adjustedCut,
    adjusted_count: adjusted.large.length,
    adjusted_giant: adjusted.giant,
    adjusted_whole_count: adjustedAll.large.length,
    adjusted_whole_giant: adjustedAll.giant,
    all_count: all.large.length,
    tissue_count: core.large.length,
    all_giant: all.giant,
    tissue_giant: core.giant,
    external_bridge: external,
    all_saddle: a,
    tissue_saddle: b,
    cores75: seeds.length,
    whole_probes: whole.points.length,
    tissue_probes: tissue.points.length,
  }
}
function graph(run, s) {
  // Regenerate the exact graph before measuring it. Rounded exports can
  // reorder equidistant edges in the initial spanning tree.
  const { nodes, edges } = model(run.cfg)
  const specification = [nodes.map((a) => [a.x, a.y, a.z]), edges.map((e) => [e.i, e.j, e.rest])]
  const hash = createHash('sha256').update(JSON.stringify(specification)).digest('hex')
  if (hash !== run.hashes.graph) throw Error('FRC graph did not reproduce')
  const distances = nodes.map((a) => Math.max(0, g.bDist[g.at(a.x, a.y, a.z)]) * s)
  const sinus = nodes.map((a) => Math.max(0, g.sDist[g.at(a.x, a.y, a.z)]) * s)
  return {
    nodes: nodes.length,
    edges: edges.length,
    degree_sd: sd(nodes.map((a) => a.degree)),
    min_degree: Math.min(...nodes.map((a) => a.degree)),
    mean_link_um: mean(edges.map((e) => e.rest)),
    max_link_um: Math.max(...edges.map((e) => e.rest)),
    blood_distance_um: mean(distances),
    sinus_distance_um: mean(sinus),
  }
}
function inspect(dir, out) {
  const audit = [],
    networks = new Map()
  for (const f of readdirSync(dir).sort()) {
    if (!/^emergence-baseline-\d+-\d+-\d+\.json\.gz$/.test(f)) continue
    const run = JSON.parse(gunzipSync(readFileSync(join(dir, f))))
    const { bankF: F, bankP: P, motionSeed: M } = run.cfg,
      s = run.cfg.length / 700
    if (run.cfg.length !== 252) throw Error('Expected matched 252 µm runs')
    for (const snapshot of run.samples) {
      const sites = [],
        labels = []
      for (const [, t, x, y, z] of snapshot.rows) {
        // Coordinates were exported in current physical µm. Return the probes
        // to the same material frame used by the online detector.
        const v = {
          x: (x * s) / snapshot.scale,
          y: (y * s) / snapshot.scale,
          z: (z * s) / snapshot.scale,
        }
        if (t < 2) {
          sites.push({ id: sites.length, ...v })
          labels.push(t)
        }
      }
      if (!snapshot.time && !networks.has(F)) networks.set(F, { F, ...graph(run, s) })
      const d = { sites, s, labels, frc: [] }
      const obs = run.records.find((r) => r.time_s === snapshot.time)
      const original = topology(d, {}, adjustedThreshold(run.records[0], obs))
      const matches = ['all', 'tissue'].every((k) =>
        ['giant', 'count'].every((v) => obs[k + '70_' + v] === original[k + '_' + v]),
      )
      const faces = topology(d, { faces: true })
      const shifted = topology(d, { shift: [6, 6, 6] })
      audit.push({
        F,
        P,
        M,
        seconds: snapshot.time,
        ...original,
        online_match: +matches,
        face_only_count: faces.tissue_count,
        face_only_giant: faces.tissue_giant,
        shifted_count: shifted.tissue_count,
        shifted_giant: shifted.tissue_giant,
      })
    }
  }
  if (!audit.length) throw Error('No completed emergence runs')
  mkdirSync(out, { recursive: true })
  for (const [name, rows] of [
    ['topology', audit],
    ['frc', [...networks.values()]],
  ]) {
    writeFileSync(join(out, name + '.csv'), csv([Object.keys(rows[0]), ...rows.map(Object.values)]))
  }
  console.table([...networks.values()])
  console.log(
    'Hourly replays',
    audit.length,
    'matching original counts and giant flags',
    audit.filter((x) => x.online_match).length,
  )
}
if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url)
  inspect(process.argv[2] ?? 'v10/local', process.argv[3] ?? 'v10/results')
