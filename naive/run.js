import fs from 'node:fs'
import { Model, phase } from './model.js'
import { Experiment } from './observer.js'
import { arms as design } from './design.js'
const [dir, arm, id] = process.argv.slice(2)
const seed = Number(id),
  [, cfg, end] = design[arm]
const s = new Model({ ...cfg, seed }),
  trial = new Experiment(s)
const field = []
const snapshot = () =>
  s.immune.map((c) => [
    c.uid,
    c.type,
    c.pos,
    c.act,
    c.present,
    c.bcl6,
    c.prdm,
    c.first,
    c.firstFate,
    phase(c),
    c.entered,
    c.contact,
    c.help,
    c.icos,
    c.cd40,
    c.il21,
    c.stim,
  ])
const digest = () => {
  let x = 0
  for (const c of s.cells)
    x = (Math.imul(x ^ c.pos ^ Math.imul(23, c.uid) ^ c.type, 1664525) + 1013904223) >>> 0
  return x
}
const initial = digest()
let pre, atStart, atEnd, reg, baseline
while (s.time < end) {
  trial.step()
  if (s.time === s.cfg.stim) {
    pre = digest()
    atStart = trial.ob.permutation()
    baseline = snapshot().map((r) => r.slice(0, 3))
  }
  if (s.time % 10 === 0 && seed === 42 && (arm.endsWith('pulse') || arm.endsWith('rest'))) {
    field.push({
      minute: s.time,
      cells: snapshot().filter((r) => r[7] >= 0 || r[15] > 0 || r[13] > 0),
      nodes: s.frc.map((a) => [a.fdc, a.lt, a.antigen]),
    })
  }
}
atEnd = trial.ob.permutation()
const pairs = [...s.closed, ...s.pairs.map((p) => s.record(p))]
const sites = s.sites.map((q) => [q.x, q.y, q.z])
const nodes = s.frc.map((a) => [a.id, a.fdc, a.lt, a.mrc, a.high, a.low, a.antigen])
const edges = s.edges.map((e) => [e.a.index, e.b.index, +e.pipe])
const cells = snapshot()
const result = {
  arm,
  seed,
  initial,
  pre,
  atStart,
  atEnd,
  cfg: s.cfg,
  geometry: s.summary,
  rows: s.history,
  centers: trial.centers,
  pairs,
  sites,
  nodes,
  edges,
  cells,
  baseline,
  field,
}
fs.mkdirSync(dir, { recursive: true })
fs.writeFileSync(dir + '/' + arm + '-' + seed + '.json', JSON.stringify(result))
const mid = s.history.find((r) => r.minute === s.cfg.stim),
  fin = s.history.at(-1)
console.log(
  arm,
  seed,
  mid.persistent,
  fin.persistent,
  fin.strict,
  fin.withFDC,
  fin.Bexcess.toFixed(1),
  fin.activeT,
  fin.activeB,
  fin.bonds,
  fin.tfh,
  fin.effT,
  fin.gcB,
  fin.plasma,
)
