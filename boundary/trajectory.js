import fs from 'node:fs'
import { gzipSync } from 'node:zlib'
import { Model } from '../naive/model.js'
const [dir, arm, seedArg, endArg] = process.argv.slice(2)
const seed = +seedArg,
  end = +endArg || 600
const base = { normal: true, depth: 8, pulse: 0, seed }
const s =
  arm === 'v5'
    ? new Model(base)
    : await (async () => {
        const { Boundary, conditions } = await import('./model.js')
        if (!Object.hasOwn(conditions, arm)) throw Error('Unknown condition')
        return new Boundary({ ...base, ...conditions[arm][1] })
      })()
const xyz = (p) => [p.x, p.y, p.z]
const snap = () => {
  const n = s.sites.length
  const uid = new Int32Array(n).fill(-1)
  for (const c of s.immune) uid[c.pos] = 2 * c.uid + c.type
  const nodes = s.frc.map((a) =>
    [a.lt, a.fdc, a.cx, a.cc, a.mrc, a.high, a.low, a.range ?? 0].map(
      (x) => Math.round(x * 10000) / 10000,
    ),
  )
  return { uid: Buffer.from(uid.buffer).toString('base64'), nodes }
}
const frames = [snap()]
while (s.time < end) {
  s.step()
  if (s.time % 10 === 0) frames.push(snap())
}
const data = {
  arm,
  seed,
  summary: s.summary,
  config: s.cfg,
  sites: s.sites.map(xyz),
  nodes: s.frc.map((a) => a.id),
  edges: s.edges.map((e) => [e.a.index, e.b.index]),
  frames,
  history: s.history,
}
fs.mkdirSync(dir, { recursive: true })
fs.writeFileSync(dir + '/' + arm + '-' + seed + '.gz', gzipSync(JSON.stringify(data), { level: 1 }))
console.log(arm, seed, end, ...['Bexcess', 'fdc', 'tEver', 'bEver'].map((k) => s.history.at(-1)[k]))
