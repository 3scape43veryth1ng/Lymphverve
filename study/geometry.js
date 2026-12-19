import { reader } from './probes.js'
import { accessible } from './mask.js'
import { radius2, grid8 } from '../organ/anatomy.js'
import { writeFileSync as write, mkdirSync } from 'node:fs'
import { csv } from '../atlas/data.js'
const s = 0.36
const p = reader({ sites: [], frc: [], s }).points
const data = p.map(({ id, x, y, z, links }) => {
  const pos = [x / s, y / s, z / s]
  return {
    id,
    x,
    y,
    z,
    normalizedRadius: Math.sqrt(radius2(...pos)),
    lumen: +grid8.insideVessel(...pos, grid8.at(...pos), 0),
    tissue: +accessible(x, y, z),
    nNeighbors: links.length,
  }
})
mkdirSync('study/results', { recursive: true })
write('study/results/probes.csv', csv([Object.keys(data[0]), ...data.map(Object.values)]))
