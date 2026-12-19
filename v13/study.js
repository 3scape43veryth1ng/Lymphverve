import plan from './protocol.json' with { type: 'json' }
import { run } from './engine.js'
import { gzipSync } from 'node:zlib'
import { mkdirSync, existsSync, renameSync, writeFileSync } from 'node:fs'
import { join } from 'node:path'
const [arm = 'rest', f = '301', dest = 'v13/runs'] = process.argv.slice(2)
const overrides = plan.main[arm] ?? plan.controls[arm]
if (!overrides || !plan.banks.includes(+f)) throw Error('Unknown experiment')
mkdirSync(dest, { recursive: true })
const name = join(dest, arm + '-' + f + '.json.gz')
if (existsSync(name)) throw Error('Recording already present')
const start = performance.now()
const r = run({ ...plan.base, F: +f, ...overrides }, (c) => {
  if (c.minute % 720 === 0)
    console.log(
      arm,
      f,
      c.minute / 60,
      c.T,
      c.B,
      c.tissue70_candidates,
      c.Tfh,
      c.GCB,
      c.plasma,
      c.tipSegments,
    )
})
console.log('finished', arm, f, (performance.now() - start) / 1000)
writeFileSync(name + '.part', gzipSync(JSON.stringify({ ...r, arm }), { level: 2 }))
renameSync(name + '.part', name)
