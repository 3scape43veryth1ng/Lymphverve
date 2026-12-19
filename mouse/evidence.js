const link = (url, s) => '<a href="' + url + '" target="_blank" rel="noreferrer">' + s + ' ↗</a>'
export function library(records) {
  const order = [11, 12, 14, 6, 4, 5, 8, 9, 2, 7, 3, 13, 1, 10]
  return (
    '<p>각 항목을 열면 원문에서 확인한 내용과 이번 모형이 적용한 범위를 볼 수 있습니다. 쪽수는 첨부 PDF의 첫 페이지부터 셉니다.</p>' +
    order
      .map((i, j) => {
        const r = records[i - 1]
        return `<details ${j === 0 ? 'open' : ''}><summary><span>${String(i).padStart(2, '0')}</span> ${r.title}　<small>${r.kind}</small></summary>
   <p>${r.observation}</p><p><strong>모형 반영</strong>　${r.model}</p>
   <p class="muted">${link(r.url, r.authors)}　PDF ${r.pages}쪽 · ${r.file}</p></details>`
      })
      .join('')
  )
}
export function panels(k) {
  if (k === 3)
    return `<h4>논문 외 참고자료</h4><p>다음 프로젝트의 문서와 구조를 참고했습니다. 외부 모델을 호출하거나 자료를 전송하지 않습니다.</p>
 <div class="group">
 <div class="panel">${link('https://github.com/ArcInstitute/arc-virtual-cell-atlas', 'Arc Virtual Cell Atlas')}<p>관찰 및 교란 단일세포 자료를 모은 아틀라스입니다. 마우스 림프절에서 시간과 위치가 확인된 실측 레이블이 없어 이번 버전에는 학습 자료로 넣지 않았습니다.</p></div>
 <div class="panel">${link('https://alphafold.ebi.ac.uk/', 'AlphaFold DB')} · AlphaFold Kinome<p>사람 ERK2, AKT1, LCK의 구조 열람을 유지했습니다. 인산화 부위나 마우스의 반응 속도를 예측하는 데 사용하지 않습니다.</p></div>
 <div class="panel">${link('https://github.com/MathCancer/PhysiCell', 'PhysiCell')} · ${link('https://github.com/PhysiBoSS/PhysiBoSS', 'PhysiBoSS')}<p>세포 물리와 세포 내 신호의 결합 설계를 참고했습니다. 이 앱은 JavaScript 수치 모형을 사용합니다. PhysiCell 엔진이나 MaBoSS를 실행하지 않습니다.</p></div>
 <div class="panel">보충 배경 문헌 · ${link('https://pubmed.ncbi.nlm.nih.gov/?term=Ansel+A+chemokine-driven+positive+feedback+loop+organizes+lymphoid+follicles', 'Ansel 외의 양성 피드백 연구')}<p>국소 B세포 지지를 분비 상태로 옮기는 구체적인 함수는 이 앱의 가설입니다. LTβR 분자 동역학 및 실제 FDC 분화는 미구현 상태입니다.</p></div></div>`
  return `<div class="grid2">
 <div class="panel"><h4>위치와 세포 정체성</h4><p>초기 좌표와 세포 유형을 독립적으로 표본 추출합니다. 피막·림프동·혈관은 먼저 주어지지만 B·T세포 구역의 경계나 중심은 없습니다. 기본 조성과 700 µm 길이는 가정값입니다.</p></div>
 <div class="panel"><h4>국소 분비의 되먹임</h4><p>모든 FRC는 같은 상태로 시작합니다. 가까운 B세포가 많을수록 CXCL13 분비가 늘고 CCL19·21은 감소한다는 가설을 시험합니다. 국소성 0은 같은 시점의 지지 신호를 다른 FRC에 재배정합니다.</p></div>
 <div class="panel"><h4>기계적 반응</h4><p>세포 유입과 유출 차이가 팽창 하중을 바꿉니다. DC 근접도는 CLEC-2–PDPN 이완의 대리값입니다. FRC 연결의 변형과 장력이 기준 길이를 바꾸고 피막이 뒤늦게 저항합니다. 실제 수일의 팽창과 증식을 보정하지 않았습니다.</p></div>
 <div class="panel"><h4>화학 신호와 물질 수송</h4><p>CCL19와 CCL21은 CCR7, CXCL13은 CXCR5를 통해 이동에 관여합니다. CCL19에 의한 탈감작, CCL21 기질 결합, 피막하동 ACKR4 제거, IL-6 반응을 계산합니다. 혈관은 투과성 흡수항이 있는 고정 구조입니다.</p></div>
 <div class="panel"><h4>분리도 검증</h4><p>가까운 두 세포가 T–T 또는 B–B인 비율에서 같은 세포 수의 무작위 기댓값을 뺍니다. 분리도 그래프를 누르면 같은 좌표에서 세포 이름만 199회 섞어 비교합니다. 높은 값으로 배중심의 형성까지 판정할 수는 없습니다.</p></div>
 <div class="panel"><h4>종과 학습 범위</h4><p>마우스 세포의 전사 반응은 가설적 지수입니다. 사람 자료로 학습한 이전 신경망은 마우스 계산에서 제외했습니다. 사람의 Visium 절편과 단백질은 참조용이며 기존 사람 모델은 소스 묶음의 index.html에 보존했습니다.</p></div>
 </div>`
}
