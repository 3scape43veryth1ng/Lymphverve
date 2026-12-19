export const arms = {
  model: {},
  naive: { primed: 0 },
  noTCR: { cognate: 0 },
  noCD40: { cd40: 0 },
  noIL21: { il21: 0 },
  noICOS: { icos: 0 },
  fixed: { retune: 0 },
  noOx: { ox: 0 },
  broad: { processLT: 0 },
  noIFN: { ifng: 0 },
  noBVEGF: { bvegf: 0 },
  noLV: { remodelLV: 0 },
  noIL7: { il7: 0 },
  noBAFF: { baff: 0 },
  gain4: { gain: 4 },
  reference: { primed: 0, processLT: 0, remodelLV: 0, legacyTie: 1 },
}
export const labels = [
  '상호작용 기본',
  '경험 B·도움 T 끄기',
  '인식 차단',
  'CD40L 차단',
  'IL-21 차단',
  'ICOSL 차단',
  '수용체 고정',
  'EBI2 이동 끄기',
  '광역 LT 추정',
  'IFN-γ 차단',
  'B세포 VEGF 끄기',
  '림프관 용량 고정',
  'FRC IL-7 끄기',
  'FRC BAFF 끄기',
  'CXCL13 최대 4배',
  'v3 재현',
]
export const second = {
  gainNoTCR: { gain: 4, cognate: 0 },
  gainFixed: { gain: 4, retune: 0 },
  gainBroad: { gain: 4, processLT: 0 },
  gainNaive: { gain: 4, primed: 0 },
  gainLV: { gain: 4, remodelLV: 0 },
  prior4: { gain: 4, primed: 0, processLT: 0, remodelLV: 0, legacyTie: 1 },
}
export const secondLabels = [
  '4배 · 인식 차단',
  '4배 · 수용체 고정',
  '4배 · 광역 LT',
  '4배 · 경험 B·도움 T 끄기',
  '4배 · 용량 고정',
  'v3 4배 재현',
]

export const stability = { shortBond: { bondTau: 90 } }
