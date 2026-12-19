import { Simulation } from './live.js'
import { DT } from '../mouse/flow.js'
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
  formed: '누적 T–B 결합',
  paired: '현재 결합 중인 쌍',
  contactsTB: '물리적 T–B 접촉 누계',
  match: '표지가 일치한 접촉 누계',
  wrong: '표지가 다른 접촉 누계',
  helped: '동시 입력을 받은 B세포 수',
  over600: '10분 이상 유지된 결합 누계',
  minutes: '총 결합 시간 (쌍·분)',
  helpIndex: 'B세포 통합 도움 지수 합',
  CD40: 'CD40 지수 합',
  IL21: 'IL-21 지수 합',
  ICOS: 'ICOS 지수 합',
  IL7R: 'T세포 IL-7R 평균',
  BAFFR: 'B세포 BAFF-R 평균',
  bFRC: 'FRC와 근접한 B세포',
  LV: '림프관 잠재 용량',
  Q: '기준 격자 유입 (µm³/s)',
  b_pp: 'B 주변 B 비율 차이 (%p)',
  t_pp: 'T 주변 T 비율 차이 (%p)',
  candidate: 'B세포 소포 후보 수',
  persistent: '지속 후보 수',
  fdcNear: 'FDC 인접 지속 후보 수',
  fdc: 'FDC 유사 세포 수',
  sep: 'B·T 분리도 (%p)',
  same: '동종 이웃 쌍 (%)',
  expected: '무작위 기대값 (%)',
  bb: 'B–B 쌍 수',
  tt: 'T–T 쌍 수',
  bt: 'B–T 쌍 수',
  vol: '상대 부피 (×)',
  stress: 'FRC 평균 장력 지수',
  yap: '기계 감지 지수',
  focus: 'FRC 국소 B 지지 지수',
  count: '전체 세포 수',
  entry: '누적 HEV 유입',
  exit: '누적 림프동 유출',
  dc: 'DC 접촉 T세포 수',
  msd: '기준 좌표 평균 제곱 변위 (µm²)',
  erk: '평균 ERK 활성',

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
  if (rows.some((r) => r[key] == null) || A.includes(null) || B.includes(null))
    return { times, A, B, diff: null, sd: null }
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
