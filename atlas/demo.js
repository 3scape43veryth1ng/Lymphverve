import { live } from './live.js'
import { gzipSync, gunzipSync } from 'node:zlib'
import fs from 'node:fs'
import assert from 'node:assert/strict'
for (const name of process.argv.slice(2).length ? process.argv.slice(2) : ['replay', 'large']) {
  const pair = JSON.parse(
    gunzipSync(Buffer.from(fs.readFileSync('boundary/' + name + '.b64', 'utf8'), 'base64')),
  )
  for (const d of pair) {
    live(d.arm, d.seed, 1200, (v) => {
      if (v.geometry) d.geometry.dcs = v.geometry.dcs
      if (v.frame) {
        const saved = d.frames[v.frame.time / 10]
        assert.equal(v.frame.cells, saved.cells)
        assert.deepEqual(v.frame.stats, saved.stats)
        assert.deepEqual(
          v.frame.nodes.map((x) => x.slice(0, 4)),
          saved.nodes,
        )
        saved.nodes = v.frame.nodes
      }
    })
    console.log(d.arm, d.seed, 'matches v6')
  }
  fs.writeFileSync(
    'atlas/' + name + '.b64',
    gzipSync(JSON.stringify(pair), { level: 7 }).toString('base64'),
  )
}
