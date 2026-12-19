import { existsSync } from 'node:fs'
import { test } from 'node:test'

// The earlier releases kept their generated trajectories outside version control.
// Only checks that consume those trajectories are conditional.
export function withArchive(relativePath) {
  return (name, check) =>
    test(
      name,
      {
        skip: existsSync(new URL('../' + relativePath, import.meta.url))
          ? false
          : 'Optional legacy archive missing: ' + relativePath,
      },
      check,
    )
}
