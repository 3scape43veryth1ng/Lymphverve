// Private RNA values stay local. Export only aggregate support diagnostics.
import fs from 'node:fs'
import { readRNA } from '../v15/model.js'
import { access } from './traffic.js'
import { solid } from '../v15/solid.js'
import { csv } from '../atlas/data.js'
import { credit } from '../v10/credit.js'
const { cells: ref } = JSON.parse(fs.readFileSync('private/v15/payload.json'))
const folder = process.argv[2] ?? 'v16/results'
fs.mkdirSync(folder, { recursive: true })
const rows = [['source', 'cohort', 'gene', 'n', 'detected', 'counts', 'credit']]
for (const [gene, [detected, counts]] of Object.entries(access.detected)) {
  rows.push(['Visium', 'mapped spots', gene, access.hev.length, detected, counts, credit])
}
for (const [cohort, test] of Object.entries({
  all: () => true,
  B: (t) => ref.types[t] === 'B',
  T: (t) => ['CD4', 'CD8', 'T', 'Treg'].includes(ref.types[t]),
  GC: (t) => ref.states[t] === 'GC',
})) {
  for (const gene of [
    'S1PR1',
    'S1PR2',
    'KLF2',
    'CD69',
    'SELL',
    'ITGAL',
    'ITGB2',
    'CCR7',
    'BCL6',
    'AICDA',
  ]) {
    const values = ref.rows
      .map(([t], id) => (test(t) ? readRNA(ref, id, gene)?.count : null))
      .filter((v) => v != null)
    rows.push([
      'single cell',
      cohort,
      gene,
      values.length,
      values.filter((v) => v > 0).length,
      values.reduce((s, v) => s + v, 0),
      credit,
    ])
  }
}
fs.writeFileSync(folder + '/detection.csv', csv(rows))
const table = [
  ['geometry', 'voxel_group', 'n', 'p10_um', 'median_um', 'p90_um', 'within_200um', 'credit'],
]
for (const [mode, field] of [
  ['previous centerlines', solid.sinusDistance],
  ['collector and cortical', access.cortex.map((x, i) => Math.min(x, access.collector[i]))],
]) {
  for (const [group, test] of [
    ['all', () => true],
    ['HEV candidates', (i) => solid.hev[i] > 0],
    ['outer half radius', (i) => solid.radius[i] > 0.5],
  ]) {
    const arr = field.filter((x, i) => test(i)).sort((a, b) => a - b)
    table.push([
      mode,
      group,
      arr.length,
      ...[0.1, 0.5, 0.9].map((p) => arr[Math.floor(p * (arr.length - 1))]),
      arr.filter((x) => x <= 200).length / arr.length,
      credit,
    ])
  }
}
fs.writeFileSync(folder + '/distances.csv', csv(table))
