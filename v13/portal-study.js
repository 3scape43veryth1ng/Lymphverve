import { Hybrid } from './engine.js'
import { Portals } from './portals.js'
import { check } from '../v12/engine.js'
import { csv } from '../atlas/data.js'
import { mkdirSync, writeFileSync } from 'node:fs'
const rows = []
for (const F of [301, 302, 303, 304])
  for (const enabled of [false, true]) {
    const m = new Hybrid({ M: 401, traffic: 402, F })
    m.portals = new Portals(m, enabled)
    const start = m.census()
    for (let j = 0; j < 180; j++) m.step()
    check(m.census(), start)
    for (const k of ['CD4', 'CD8', 'B']) {
      const data = m.portals.traffic.filter((a) => a[0] === k)
      const events = m.system.stats[k]
      if (data.length !== events.entered) throw Error('Passage accounting')
      const wait = data.map((a) => a[3]).sort((a, b) => a - b)
      rows.push({
        F,
        gate: enabled ? 'DC-weighted' : 'base',
        type: k,
        encounters: events.offered,
        arrested: events.arrested,
        admitted: events.entered,
        expired: events.expired,
        pending: events.arrested - events.entered - events.expired,
        nearDC: data.filter((a) => a[2]).length,
        sites: new Set(data.map((a) => a[1])).size,
        medianWait: wait[Math.floor(wait.length / 2)],
      })
    }
  }
mkdirSync('v13/results', { recursive: true })
writeFileSync('v13/results/portals.csv', csv([Object.keys(rows[0]), ...rows.map(Object.values)]))
