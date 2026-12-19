// Relative CPU demand of stepping only. No rendering, setup, analysis or serialization.
import { model } from '../v10/engine.js'
import { Hybrid } from './engine.js'
import { writeFileSync, mkdirSync } from 'node:fs'
import { csv } from '../atlas/data.js'
const rows = []
for (const [name, dt, system] of [
  ['hybrid', 60, new Hybrid({ F: 301, M: 401, P: 301, traffic: 402, pattern: 'anatomical' })],
  [
    'fine',
    2,
    model({
      seed: 301,
      bankF: 301,
      bankP: 301,
      motionSeed: 401,
      trafficSeed: 402,
      anatomicalStart: true,
      homeostasis: true,
      evidence: 'baseline',
    }),
  ],
]) {
  const advance = (seconds) => {
    for (let i = 0; i < seconds / dt; i++) system.step()
  }
  advance(120)
  for (let j = 1; j <= 3; j++) {
    const t = performance.now(),
      cpu = process.cpuUsage()
    advance(1200)
    const usage = process.cpuUsage(cpu)
    rows.push({
      name,
      interval: j,
      dt,
      sim_s: 1200,
      wall_ms: performance.now() - t,
      cpu_ms: (usage.user + usage.system) / 1000,
    })
  }
}
mkdirSync('v13/results', { recursive: true })
writeFileSync('v13/results/benchmark.csv', csv([Object.keys(rows[0]), ...rows.map(Object.values)]))
console.table(rows)
