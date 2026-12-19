// Use the same landmark initialization and timing stream as the two-second check.
import { run } from './engine.js'
import { mkdirSync, writeFileSync } from 'node:fs'
import { gzipSync } from 'node:zlib'
import { join } from 'node:path'
const dir = process.argv[2] ?? 'private/fine'
mkdirSync(dir, { recursive: true })
for (const F of [301, 302]) {
  const result = run({ F, pattern: 'anatomical', M: 401, traffic: 402, hours: 1 }, undefined, 60)
  writeFileSync(join(dir, 'hybrid-' + F + '.json.gz'), gzipSync(JSON.stringify(result)), {
    flag: 'wx',
  })
}
