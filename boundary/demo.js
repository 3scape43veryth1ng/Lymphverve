import { run } from './replay.js'
import { gzipSync } from 'node:zlib'
import fs from 'node:fs'
import assert from 'node:assert/strict'
const dir = process.argv[2]
const seed = +(process.argv[3] || 301)
if (![301, 402].includes(seed)) throw Error('Invalid example')
let bundle = []
for (const arm of seed === 301 ? ['v5', 'strong'] : ['bigV5', 'larger']) {
  const demo = { frames: [] }
  run(arm, seed, 1200, (v) => {
    if (v.frame) demo.frames.push(v.frame)
    if (v.geometry) Object.assign(demo, v)
  })
  if (dir) {
    const x = JSON.parse(fs.readFileSync(dir + '/' + arm + '-' + seed + '.json'))
    for (const [i, f] of demo.frames.entries()) {
      assert.deepEqual(f.stats, x.series[i].stats)
      assert.equal(f.excess, x.series[i].excess)
    }
  }
  bundle.push(demo)
  console.log(arm, demo.frames[60].stats[1])
}
fs.writeFileSync(
  seed === 301 ? 'boundary/replay.b64' : 'boundary/large.b64',
  gzipSync(JSON.stringify(bundle), { level: 7 }).toString('base64'),
)
