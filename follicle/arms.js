export const arms = {
  atlas: {},
  v2: { mechanism: 0 },
  gain4: { gain: 4 },
  noFDC: { fdc: 0 },
  noCXCR5: { cxcr5: 0 },
  reassign: { locality: 0 },
  uniform: { hetero: 0 },
  noLT: { feedback: 0 },
  noGeo: { spatial: 0 },
  gain2: { gain: 2 },
  gain4Reassign: { gain: 4, locality: 0 },
  gain4NoCX: { gain: 4, cxcr5: 0 },
}
export const names = [
  '아틀라스 기본',
  '이전 모형 v2',
  'FDC 분비 4배',
  'FDC 성숙 끄기',
  'B세포 CXCR5 끄기',
  '분비 위치 재배정',
  '분비량 균일화',
  'LT 입력 끄기',
  'GeoMx 가중치 끄기',
  'FDC 분비 2배',
  '4배 · 위치 재배정',
  '4배 · CXCR5 끄기',
]

export const followups = {
  weakTNF: { tnf: 0.5 },
  gain4Weak: { gain: 4, tnf: 0.5 },
  spreadExtra: { gain: 4, localExtra: 0 },
}
export const followNames = ['TNF 지지 ½', '4배 · TNF 지지 ½', '4배 · 추가분 균등 분배']
export const boundaries = {
  noPressure: { gain: 4, dp: 0 },
  noTraffic: { gain: 4, entry: 0, egress: 0 },
  noSink: { gain: 4, ackr: 0 },
  combined: { gain: 4, dp: 0, entry: 0, egress: 0, ackr: 0 },
}
export const boundaryNames = ['압력 차 0', '세포 출입 0', 'ACKR4 제거 0', '세 효과 모두 0']
