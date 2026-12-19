export const design = {
  rest: ['무자극 유지', { pulse: 0 }, 600],
  pulse: ['항원 유입', {}, 600],
  noCX: ['B세포 CXCR5 끄기', { cxcr5: 0, pulse: 0 }, 600],
  noLT: ['기질 LT·TNF 반응 끄기', { feedback: 0, pulse: 0 }, 600],
  noGuide: ['그물망 방향 유도 끄기', { guidance: 0, pulse: 0 }, 600],
  sparse: ['FRC 연결 감소', { degree: 4, pulse: 0 }, 600],
  low: ['낮은 밀도', { depth: 20, pulse: 0 }, 600],
  high: ['높은 밀도', { depth: 10, pulse: 0 }, 600],
  noDC: ['DC 제시 차단', { dc: 0 }, 600],
  noBCR: ['BCR 포획 차단', { bcr: 0 }, 600],
  noPair: ['T–B 인식 차단', { recognition: 0 }, 600],
  noCD40: ['CD40L 입력 차단', { cd40: 0 }, 600],
  rare: ['좁은 인식 범위', { width: 0.00002 }, 600],
  large: ['선형 크기 1.2배', { size: 1.2, pulse: 0 }, 600],
}
export const seeds = [42, 43, 44, 101, 102, 103]

export const normal = {}
for (const key of Object.keys(design)) {
  const [name, settings, stop] = design[key]
  normal['m_' + key] = [
    name,
    { ...settings, normal: true, depth: key === 'high' ? 6 : key === 'low' ? 10 : 8 },
    stop,
  ]
}
export const arms = { ...normal, ...design }
