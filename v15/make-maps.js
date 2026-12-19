import fs from 'node:fs'
import { develop } from './fields.js'
const input = JSON.parse(fs.readFileSync(process.argv[2] ?? 'private/v15/payload.json'))
fs.writeFileSync(process.argv[3] ?? 'v15/maps.json', JSON.stringify(develop(input.spots)) + '\n')
