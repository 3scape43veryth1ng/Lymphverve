import { Simulation } from './simulation.js'
import { DT } from './flow.js'
export function* paired(config, custom, key, value, seconds, count) {
  const rows = []
  for (let j = 0; j < count; j++) {
    const seed = ((config.seed - 1 + j) % 4294967295) + 1
    for (const arm of ['A', 'B']) {
      const cfg = { ...config, seed, [key]: arm === 'A' ? config[key] : value }
      const trial = new Simulation(cfg, custom)
      const save = () => rows.push({ seed, arm, key, value: cfg[key], ...trial.history.at(-1) })
      save()
      for (let s = 0; s < seconds; s += DT) {
        trial.step()
        if (trial.time % 10 === 0) save()
        if (trial.time % 10 === 0)
          yield { rows, progress: (j * 2 + (arm === 'A' ? 0 : 1) + trial.time / seconds) / (2 * count) }
      }
    }
  }
  return rows
}
export const met = {
  b: '소포 내 B세포 비율 (%)',
  t: '부피질 내 T세포 비율 (%)',
  msd: '평균 제곱 변위 (µm²)',
  erk: '평균 ERK 활성',
  fos: 'FOS 반응 지수',
  pairs: '접촉 쌍 수',
}
export function summary(rows, key) {
  const times = [...new Set(rows.map((r) => r.time))].sort((a, b) => a - b)
  const means = (a) => (a.length ? a.reduce((x, y) => x + y) / a.length : null)
  const series = (arm) =>
    times.map((t) =>
      means(rows.filter((r) => r.arm === arm && r.time === t && r[key] != null).map((r) => r[key])),
    )
  const A = series('A'),
    B = series('B')
  const diffs = rows
    .filter((r) => r.arm === 'A' && r.time === times.at(-1) && r[key] != null)
    .map((r) => rows.find((b) => b.seed === r.seed && b.arm === 'B' && b.time === r.time)[key] - r[key])
  const diff = means(diffs)
  const sd =
    diffs.length > 1
      ? Math.sqrt(diffs.reduce((x, v) => x + (v - diff) ** 2, 0) / (diffs.length - 1))
      : null
  return { times, A, B, diff, sd }
}
