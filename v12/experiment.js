import { run } from './engine.js'
import protocol from './protocol.json' with { type: 'json' }
import { mkdirSync, writeFileSync, existsSync, renameSync } from 'node:fs'
import { join } from 'node:path'
import { gzipSync } from 'node:zlib'

const [arm = 'rest', bank = '301', stream = '0', folder = 'v12/runs'] = process.argv.slice(2)
const arms = {
  extend: { hours: 336 },
  lowEntry: { entry: 0.8 },
  highEntry: { entry: 1.2 },
  rest: {},
  mixed: { pattern: 'mixed' },
  pulse: protocol.challenge,
  ...protocol.controls,
}
if (!Object.hasOwn(arms, arm) || !protocol.streams[stream]) throw Error('Unknown experiment')
const cfg = { F: +bank, P: 301, ...protocol.streams[stream], hours: protocol.hours, ...arms[arm] }
mkdirSync(folder, { recursive: true })
const name = join(folder, [arm, bank, stream].join('-') + '.json.gz')
if (existsSync(name)) throw Error('Choose a new output folder to preserve ' + name)
const r = run(
  cfg,
  (a) => {
    if (a.minute % 720 === 0)
      console.log(name, a.minute / 60, a.N, a.T, a.B, a.volume.toFixed(4), a.tissue70_minutes)
  },
  protocol.frameHours * 60,
)
writeFileSync(name + '.tmp', gzipSync(JSON.stringify({ ...r, arm, stream: +stream }), { level: 3 }))
renameSync(name + '.tmp', name)
