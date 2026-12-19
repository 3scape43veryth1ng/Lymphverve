// Optional diffusional delay for intracellular lumped reactions.
// An effective C-alpha radius does not determine an enzyme's activity.
import { numeric } from './registry.js'
import kinases from '../organ/kinases.json' with { type: 'json' }
const mapping = new Map(kinases.rows.map((r) => [r.accession, r.gene]))
export function mobilityTable(rows) {
  const table = {}
  for (const r of rows) {
    if (
      !mapping.has(r.accession) ||
      mapping.get(r.accession) !== r.gene ||
      Object.hasOwn(table, r.gene)
    )
      throw Error('Unknown or duplicate mouse protein: ' + r.accession)
    table[r.gene] = numeric(r.mean_D_um2s, 0.001, 1000)
  }
  return table
}
export function passage(table, gene, radius) {
  return table?.[gene] ? radius ** 2 / (6 * table[gene]) : 0
}
