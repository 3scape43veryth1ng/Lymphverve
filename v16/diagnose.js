// Replay the two historical geometries. Change only the exit term when scoring
// the same risk set. Never feed a counterfactual probability back into a run.
import { LocalNode, maps } from '../v15/model.js'
import { cells } from '../v14/model.js'
import { solid } from '../v15/solid.js'
import { access } from './traffic.js'
import fs from 'node:fs'
const { cells: reference } = JSON.parse(fs.readFileSync('private/v15/payload.json'))
const out = process.argv[2] ?? 'v16/results'
fs.mkdirSync(out, { recursive: true })
const section = maps.fields[7],
  volume = solid.lymph
const results = []
for (const seed of [301, 302, 303]) {
  for (const whole of [false, true]) {
    const m = new LocalNode(cells, { whole, free: false, reference, seed, recordEvents: false })
    m.pulse(1170)
    const stats = ['initial', 'through6h'].map((window) => ({
      seed,
      whole,
      window,
      eligible: 0,
      sectionNear: 0,
      volumeNear: 0,
      old200: 0,
      new200: 0,
      sectionGate: 0,
      volumeGate: 0,
      sectionRisk: 0,
      volumeRisk: 0,
    }))
    function measure(s) {
      for (let h = 0; h < m.rows.length; h++) {
        const g = m.g[h]
        if (!m.alive[h] || g === 5 || g > 6) continue
        const i = m.spot[h],
          a = m.profile(h),
          u = section[i],
          v = volume[i]
        s.eligible++
        s.sectionNear += Number(u > 0.45)
        s.volumeNear += Number(v > 0.45)
        s.old200 += Number(solid.sinusDistance[i] <= 200)
        s.new200 += Number(Math.min(access.collector[i], access.cortex[i]) <= 200)
        s.sectionGate += u
        s.volumeGate += v
        const recovery = m.path[h] === 0 ? 1 : 1 - Math.exp(-(m.minute - m.birth[h]) / 90)
        const retention =
          (1 - (a?.retention ?? 0) * 0.7) * (1 - 0.9 * m.signal[h]) * (m.partner[h] >= 0 ? 0 : 1)
        const base = 0.004 * recovery * retention * (0.55 + (a?.egress ?? 0.1))
        const support = (g === 0 ? m.fields[4][i] : m.il7[i]) * (0.5 + (a?.survival ?? 0.1))
        const loss = 0.000009 / (1 + 3 * support)
        const chance = (x) => (-Math.expm1(-x - loss) * x) / (x + loss)
        s.sectionRisk += chance(base * u)
        s.volumeRisk += chance(base * v)
      }
    }
    measure(stats[0])
    const original = m.exchange.bind(m)
    m.exchange = () => {
      measure(stats[1])
      original()
    }
    m.advance(360)
    Object.assign(stats[1], {
      entries: m.counters.entered,
      out: m.counters.exited,
      loss: m.counters.deaths,
      resident: m.active,
    })
    results.push(...stats)
    console.log(seed, whole, m.counters.exited, stats[1].sectionRisk, stats[1].volumeRisk)
    fs.writeFileSync(out + '/matched.json', JSON.stringify(results, null, 2) + '\n')
  }
}
