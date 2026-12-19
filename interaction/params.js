// Default, min, max, step, unit, description. 0/1 interventions are model switches.
export const settings = {
  primed: [1, 0, 1, 1, '', '항원 경험 집단'],
  cognate: [1, 0, 1, 1, '', 'TCR–pMHC II 인식'],
  cd40: [1, 0, 1, 1, '', 'CD40L → B세포'],
  il21: [1, 0, 1, 1, '', 'IL-21 → B세포'],
  icos: [1, 0, 1, 1, '', 'ICOSL → T세포'],
  bondTau: [900, 30, 1800, 30, 's', 'T–B 결합 시간 상수'],
  retune: [1, 0, 1, 1, '', 'CCR7·CXCR5 재조정'],
  ox: [1, 0, 1, 1, '', 'EBI2 이동'],
  processLT: [1, 0, 1, 1, '', 'FRC 접촉 한정 LT'],
  il7: [1, 0, 1, 1, '', 'FRC IL-7'],
  baff: [1, 0, 1, 1, '', 'FRC BAFF'],
  remodelLV: [1, 0, 1, 1, '', '림프관 용량 피드백'],
  ifng: [1, 0, 1, 1, '', 'T세포 IFN-γ'],
  bvegf: [1, 0, 1, 1, '', 'B세포 VEGF 기여'],
  airway2: [0, 0, 1, 1, '', '기도 가설 · IL-4/13'],
  airway17: [0, 0, 1, 1, '', '폐 해소기 가설 · IL-17A'],
  legacyTie: [0, 0, 1, 1, '', '이전 FRC 동률 규칙'],
  ltvegf: [0, 0, 1, 1, '', '가설 · LT → FRC VEGF'],
}
export const config = Object.fromEntries(Object.entries(settings).map(([k, v]) => [k, v[0]]))
export const params = Object.fromEntries(
  Object.entries(settings).map(([k, v]) => [k, [v[5], ...v.slice(1, 5)]]),
)
