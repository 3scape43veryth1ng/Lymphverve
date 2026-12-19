import spatialRows from './neighbors.csv' with { type: 'text' }
import spatialSummary from './neighbors_summary.csv' with { type: 'text' }
import brief from './runs/short.csv' with { type: 'text' }
import briefPairs from './runs/short_pairs.csv' with { type: 'text' }
import extra from './runs/extra_end.csv' with { type: 'text' }
import extraPairs from './runs/extra_pairs.csv' with { type: 'text' }
import legacy from './runs/legacy_end.csv' with { type: 'text' }
import coverage from './coverage.csv' with { type: 'text' }
import regions from './regions.csv' with { type: 'text' }
import { arms, labels, second, secondLabels } from './arms.js'
import all from './runs/series.csv' with { type: 'text' }
import pairs from './runs/pairs.csv' with { type: 'text' }
import raw from './runs/end.csv' with { type: 'text' }
import markers from './markers.json' with { type: 'json' }
import refs from './evidence.json' with { type: 'json' }
import { names } from './network.js'
import { phenotypes } from '../follicle/stroma.js'
import { parse } from '../follicle/study.js'
import { asCSV } from './io.js'
const series = parse(all),
  end = parse(raw),
  keys = Object.keys(arms)
const id = (x) => document.getElementById(x)
const fmt = (x, n = 1) => (x == null ? '—' : (+x).toFixed(n))
const mean = (r, k) => r.reduce((s, v) => s + v[k], 0) / r.length
const table = (h, v) =>
  '<div class="tabScroll"><table><tr>' +
  h.map((x) => '<th>' + x + '</th>').join('') +
  '</tr>' +
  v.map((a) => '<tr>' + a.map((s) => '<td>' + s + '</td>').join('') + '</tr>').join('') +
  '</table></div>'
export function samplesFor(defaults) {
  return [2, 3, 4, 5, 1, 6, 7, 8, 9, 10, 11, 12, 13, 14].map((i) => {
    const arm = keys[i],
      key = Object.keys(arms[arm])[0],
      value = arms[arm][key]
    const rows = series
      .filter((r) => r.arm === arm || r.arm === 'model')
      .map(({ arm: a, ...r }) => ({
        arm: a === arm ? 'B' : 'A',
        key,
        value: a === arm ? value : defaults[key],
        ...r,
      }))
    return {
      settings: { config: defaults, key, value, seconds: 1200, count: 3, initialCells: null },
      label: labels[i],
      rows,
    }
  })
}
export function cohort(c, cfg) {
  if (c.t === 0 && c.effector) return '효과기 T · IFN-γ 입력'
  if (c.t <= 1 && c.tag && cfg.primed)
    return (c.t ? '항원 경험 B' : '도움 T') + ' · ' + (c.tag === 1 ? 'A' : 'B')
  return c.t === 0 ? '일반 T세포' : c.t === 1 ? '일반 B세포' : ''
}
export function pairFile(s) {
  const list = s.net.closed.concat(s.net.active.map((p) => s.net.record(p)))
  return list.length ? asCSV(list) : 't_id,b_id,tag,start_s,duration_s,help_s,ended'
}
const u = (name, i, k, v, label) =>
  '<button class="textBtn jump" data-' + name + '="' + i + '">' + label + ' ↗</button>'
const title = (k, v) => '<div>' + k + '<strong>' + v + '</strong></div>'
function scene(s, save, select) {
  const n = s.net,
    r = n.metrics()
  const list = n.active.slice().sort((a, b) => b.seconds - a.seconds)
  const rows = list
    .slice(0, 12)
    .map((p, i) => [
      u('hit', i, 0, 0, 'T' + (p.t.uid + 1) + ' ↔ B' + (p.b.uid + 1)),
      p.t.tag === 1 ? 'A' : 'B',
      p.seconds,
      fmt(p.t.icos, 2),
      fmt(p.b.cd40, 2),
      fmt(p.b.il21, 2),
      fmt(p.b.help, 2),
    ])
  id('labBody').innerHTML =
    '<div class="readouts">' +
    title('누적 T–B 접촉', n.closeTotal) +
    title('현재 결합', n.active.length + '쌍') +
    title('누적 동시 입력 B세포', n.helped + '개') +
    '</div>' +
    '<div class="circuit"><div><b>항원 경험 B세포</b><span>CCR7 반응 증가</span></div><section>pMHC II · ICOSL　→<br>←　CD40L · IL-21</section><div><b>도움 T세포</b><span>CXCR5 반응 증가</span></div></div>' +
    '<p>현재 실행 ' +
    s.time +
    '초 · ' +
    (s.cfg.primed ? '미리 준비된 집단을 포함합니다.' : '경험 B·도움 T가 꺼져 있습니다. 효과기 T세포는 남습니다.') +
    ' 두 표지 A와 B는 가상의 특이성입니다. 인식이 켜져 있고 표지가 일치한 두 세포가 접촉해야 결합할 수 있습니다. 30초 이상 결합하면 도움 신호를 갱신합니다.</p>' +
    '<div class="flex between"><h4>가장 오래 유지 중인 결합 · 최대 12쌍</h4><button id="dlContacts" class="outline">모든 결합 CSV</button></div>' +
    (rows.length
      ? table(['결합 추적', '표지', '시간 (초)', 'T · ICOS', 'B · CD40', 'B · IL-21', 'B · 통합'], rows)
      : '<div class="panel">현재 결합이 없습니다. 시뮬레이션을 재생하면 접촉을 관찰할 수 있습니다.</div>') +
    '<p class="muted">결합 번호를 누르면 해당 B세포를 확대합니다. 접촉은 물리적으로 새로 만난 횟수이며 재접촉을 포함합니다. 현재까지 표지 일치 ' +
    r.match +
    '회, 불일치 ' +
    r.wrong +
    '회, 결합 시작 ' +
    r.formed +
    '회, 10분 이상 ' +
    r.over600 +
    '회입니다. 동시 입력은 CD40과 IL-21 입력을 모두 받은 서로 다른 B세포 수입니다.</p>'
  id('dlContacts').onclick = () => save('current-pairs.csv', pairFile(s))
  document
    .querySelectorAll('[data-hit]')
    .forEach((b) => (b.onclick = () => select(list[+b.dataset.hit].b)))
}
function control(save, start, k) {
  const fields =
    k === 1
      ? ['contactsTB', 'formed', 'over600', 'helped', 'helpIndex', 'fdc', 'persistent']
      : ['IL7R', 'BAFFR', 'bFRC', 'LV', 'Q', 'exit', 'b_pp']
  const labels2 =
    k === 1
      ? ['접촉', '결합 시작', '≥10분', '동시 입력 B', '통합 지수 합', 'FDC 유사', '지속 후보']
      : ['IL-7R', 'BAFF-R', 'B–FRC 근접', '용량 지수', '기준 유입 µm³/s', '세포 유출', 'B 이웃 %p']
  const rows = keys.map((a, i) => [
    u('run', i, 0, 0, labels[i]),
    ...fields.map((f) =>
      fmt(
        mean(
          end.filter((d) => d.arm === a),
          f,
        ),
        ['IL7R', 'BAFFR', 'LV'].includes(f) ? 3 : 1,
      ),
    ),
  ])
  id('labBody').innerHTML =
    '<div class="flex between"><div>20분 · 4,000개 세포 · 시드 42–44 평균</div><button id="labEnd" class="outline">48회 종점 CSV</button></div>' +
    '<p class="muted">조건 이름을 누르면 현재 상태와 사용자 좌표를 초기화하고 시드 42로 새 실행을 시작합니다. 내보내기로 먼저 저장할 수 있습니다.</p>' +
    table(['실행 조건', ...labels2], rows) +
    (k === 1
      ? '<p>결합 시작과 10분 이상은 누적 사건 수입니다. 동시 입력은 두 경로가 모두 켜져 30초 이상 결합한 B세포 수입니다. 통합 지수 합은 현재 B세포별 CD40과 IL-21 반응의 곱을 시간에 따라 완화해 합친 수치입니다. 10분 이상 결합 수는 관찰 종료에 따라 과소평가될 수 있습니다.</p>'
      : '<p>IL-7R과 BAFF-R은 각 집단의 평균 반응입니다. 생존과 사멸은 직접 계산하지 않습니다. 용량 지수는 림프관 격자의 평균 잠재 반응으로 피드백을 끈 경우에도 기록됩니다. 투과도와 유출에는 피드백을 켠 경우에만 반영됩니다. v3 재현은 항원 경험 집단과 용량 피드백을 끄고 광역 LT를 적용한 조건입니다.</p>') +
    '<div class="flex"><button id="labSeries" class="outline">시계열 CSV</button><button id="labPairs" class="outline">결합 기록 CSV</button></div>'
  id('labSeries').onclick = () => save('series.csv', all)
  id('labPairs').onclick = () => save('pairs.csv', pairs)
  id('labEnd').onclick = () => save('end.csv', raw)
  document
    .querySelectorAll('[data-run]')
    .forEach((b) => (b.onclick = () => start(arms[keys[+b.dataset.run]])))
}
export const principles = `<div class="group">
<div class="panel"><h4>T세포와 B세포의 만남</h4>두 집단에서 각각 약 20%를 항원 경험 B세포와 이미 준비된 도움 T세포로 설정한 관찰용 조건입니다. A·B 두 표지는 위치와 독립입니다. 특이성이 맞고 물리적으로 만난 세포는 짝을 이뤄 함께 이동합니다. 별도 효과기 T세포는 약 12%로 설정했습니다. B세포의 ICOSL 입력은 도움 T세포의 ICOS 지수를 높이고 이후 CD40L·IL-21 입력을 증폭합니다. CCR7·CXCR5 반응이 만날 확률에 영향을 줍니다.</div>
<div class="panel"><h4>FRC의 서로 다른 역할</h4>CCL19·CCL21, CXCL13, EBI2 리간드의 공간 분포로 이동을 유도합니다. FRC의 IL-7과 BAFF는 T세포와 B세포의 생존 지지 신호로 따로 계산합니다. B세포가 FRC 본체나 돌기에 접근해야 막 결합 LT 입력을 전달합니다. FDC 유사 상태가 생기는 위치와 B세포 소포 위치를 지정하지 않습니다.</div>
<div class="panel"><h4>림프관과 유체</h4>B세포·기질세포·골수계의 VEGF 대리 입력과 일부 효과기 T세포의 IFN-γ 대리 입력이 기존 림프관의 국소 용량에 영향을 줍니다. 2분마다 투과도를 바꾸고 Stokes–Brinkman 흐름을 다시 계산합니다. 새 혈관 가지는 생성하지 않습니다. 기도 유래 IL-4/13, 폐 해소기의 IL-17A, LT 유도 FRC VEGF는 별도 가설로 기본값이 0입니다.</div>
<div class="panel"><h4>적용 범위</h4>전사체는 상대 발현의 근거입니다. 세포 비율, 30초 지연, 결합 해제 확률, 용량과 신호 시정수는 모형 가정입니다. 수일에 걸친 분화나 림프관 변화를 압축했으므로 생체 시간을 예측하지 않습니다. 소포 후보를 배중심이나 기능적 면역 반응으로 판정하지 않습니다.</div></div>`
function mixing() {
  const source = { Xenium: 'Xenium · 11시야', model0: '모형 · 시작', model1200: '모형 · 20분' }
  const rows = parse(spatialSummary)
    .filter((x) => x.k === 6 || x.k === 1)
    .sort((a, b) => a.k - b.k)
  return (
    '<h4>마우스 Xenium · 세포 이웃의 구성</h4><p>B·T 중 가장 가까운 이웃이 다른 유형인 비율과, 각 섬유아세포에서 가까운 림프구 6개에 B와 T가 모두 포함된 비율을 비교합니다. 각 열은 시야 또는 시드별 값의 중앙값입니다.</p>' +
    table(
      ['표본', '이웃 정의', '관찰 %', '무작위 %', '차이 %p', '거리 µm'],
      rows.map((x) => [
        source[x.source],
        x.k === 1 ? 'B↔T 최근접' : '기질 주변 6개',
        ...['observed', 'random', 'difference', 'median_radius_um'].map((k) => fmt(x[k])),
      ]),
    ) +
    '<p class="muted">무작위 기준은 각 절편 안에서 B·T 위치를 고정한 채 두 세포형의 표지만 섞었을 때의 기댓값입니다. 거리는 마지막 이웃까지의 평면 거리 중앙값입니다. 모형은 두께 20 µm로 나눴습니다. 실제 섬유아세포 주석은 모형의 FRC보다 넓고 세포 밀도, 시점, 자극도 다릅니다. 근접성으로 직접 결합이나 항원 특이성을 판별할 수 없습니다.</p><button class="outline" id="adjacent">시야별 이웃 통계 CSV</button>'
  )
}
export function references(el, save) {
  el.innerHTML =
    '<h4>추가한 기질세포 표지 · 마우스 아틀라스</h4><p>Rodda 등에서 파생된 9개 아형 평균표 중 4개 상태를 계산에 사용합니다. 표의 숫자는 공개 자료의 발현 척도입니다.</p>' +
    table(
      ['상태', ...names],
      phenotypes.map((n) => [n, ...names.map((k) => fmt(markers[n][k], 4))]),
    ) +
    '<button class="outline" id="newMarkers">전체 9개 아형 CSV</button><h4>GeoMx · 공간 RNA 가용성</h4><p>이전 연구의 마우스 림프절 90개 영역에서 두 유전자에 수치가 모두 있는 경우를 세었습니다. 표는 Q3 보정값의 유전자별 중앙값입니다. 혼합 영역의 동시 측정은 세포 간 접촉이나 단백질 작용을 입증하지 않습니다.</p>' +
    table(
      ['신호', '수용체', '두 값이 있는 영역', '신호 중앙값', '수용체 중앙값'],
      parse(coverage).map((r) => [
        r.gene1,
        r.gene2,
        r.available_both + ' / 90',
        fmt(r.median1, 3),
        fmt(r.median2, 3),
      ]),
    ) +
    '<button class="outline" id="regions4">90개 영역 CSV</button>' +
    mixing() +
    '<h4>첨부 논문 5편과 추가 문헌</h4>' +
    refs
      .map(
        ([type, author, title, doi, where, obs, use]) =>
          '<details><summary>' +
          author +
          '　<span class="muted">' +
          type +
          '</span></summary><p><a target="_blank" rel="noreferrer" href="https://doi.org/' +
          doi +
          '">' +
          title +
          ' ↗</a></p><p class="muted">' +
          where +
          '</p><p>' +
          obs +
          '</p><p><b>모델 적용　</b>' +
          use +
          '</p></details>',
      )
      .join('')
  id('adjacent').onclick = () => save('neighbors.csv', spatialRows)
  id('regions4').onclick = () => save('regions.csv', regions)
  id('newMarkers').onclick = () =>
    save('mouse-profiles.csv', asCSV(Object.entries(markers).map(([cell, r]) => ({ cell, ...r }))))
}
export function lab(s, open, save, start, select, tab = 0) {
  const tabs = [
    '실시간 결합',
    'T–B 대조',
    'FRC·림프관 대조',
    '작동 원리',
    '논문과 데이터',
    '소포 재검증',
    '결합 시간',
  ]
  open(
    '세포 상호작용 · v4',
    '<div class="dlgTabs">' +
      tabs
        .map((t, i) => '<button class="' + (tab === i ? 'active' : '') + '">' + t + '</button>')
        .join('') +
      '</div><div id="labBody"></div>',
    true,
    'study',
  )
  document
    .querySelectorAll('.dlgTabs button')
    .forEach((b, i) => (b.onclick = () => lab(s, open, save, start, select, i)))
  if (tab === 0) scene(s, save, select)
  else if (tab === 1 || tab === 2) control(save, start, tab)
  else if (tab === 3) id('labBody').innerHTML = principles
  else if (tab === 4) references(id('labBody'), save)
  else if (tab === 5) followup(save, start)
  else durationStudy(save, start)
}
function followup(save, start) {
  const rows = parse(extra),
    a = end.filter((o) => o.arm === 'gain4').concat(rows)
  const options = ['gain4', ...Object.keys(second)]
  const titles = ['4배 기본', ...secondLabels]
  const header = ['조건', '발생 / 3', '평균 지속', 'B 이웃 %p', 'T 이웃 %p', '결합', 'FDC 유사']
  const data = options.map((k, i) => {
    const v = a.filter((r) => r.arm === k)
    return [
      u('extra', i, 0, 0, titles[i]),
      v.filter((o) => o.persistent > 0).length,
      ...['persistent', 'b_pp', 't_pp', 'formed', 'fdc'].map((f) => fmt(mean(v, f), 2)),
    ]
  })
  const st = parse(legacy),
    s = end.concat(rows)
  const unit = ['model', 'fixed', 'gain4', 'gainFixed', 'gainBroad', 'gainNaive', 'gainNoTCR', 'gainLV']
  const tbl = unit.map((k) => {
    const v = s.filter((r) => r.arm === k),
      w = st.filter((r) => r.arm === k)
    return [
      labels[keys.indexOf(k)] || secondLabels[Object.keys(second).indexOf(k)],
      ...['persistent', 'formed'].flatMap((f) => [fmt(mean(v, f), 2), fmt(mean(w, f), 2)]),
    ]
  })
  id('labBody').innerHTML =
    '<h4>CXCL13의 최대 분비 배율 4 · 추가 18회</h4><p>4배 기본은 주 분석의 세 실행입니다. 나머지는 동일한 초기 배치에서 각 조건을 바꾼 20분 대조입니다. 조건을 누르면 현재 실행과 사용자 좌표를 지우고 시드 42로 시작합니다.</p>' +
    table(header, data) +
    '<p>발생은 지속 후보가 관찰된 시드 수입니다. 평균 지속은 실행별 20분의 후보 수 평균입니다. v3 재현은 초기 규칙을 복원한 복합 대조입니다.</p><div class="flex"><button class="outline" id="extraEnd">추가 18회 CSV</button><button class="outline" id="extraEvents">추가 결합 기록 CSV</button></div>' +
    '<h4>FRC 돌기 방향 선택의 민감도</h4><p>가까운 돌기가 같은 끝점을 공유하면 제곱거리 차이가 10⁻⁹ µm² 이하인 경우 먼저 등록한 돌기를 선택합니다. 이전 규칙은 반올림 오차에도 선택이 달라질 수 있었습니다. 같은 66회 설정을 두 방식으로 확인했습니다. 아래는 시드 3개의 평균입니다.</p>' +
    table(['조건', '지속 · 고정', '지속 · 이전', '결합 · 고정', '결합 · 이전'], tbl) +
    '<p class="muted">두 계산은 같은 초기 배치와 시드를 사용합니다. 독립 표본 수를 늘리지 않습니다. v3 재현은 항상 이전 규칙을 사용합니다. 모든 수치는 모형 내 결과입니다.</p><button id="legacy" class="outline">이전 규칙 결과 CSV</button>'
  id('legacy').onclick = () => save('legacy.csv', legacy)
  id('extraEnd').onclick = () => save('extra-end.csv', extra)
  id('extraEvents').onclick = () => save('extra-pairs.csv', extraPairs)
  document
    .querySelectorAll('[data-extra]')
    .forEach((b) => (b.onclick = () => start({ ...arms, ...second }[options[+b.dataset.extra]])))
}

function durationStudy(save, start) {
  const samples = [series.filter((r) => r.arm === 'model'), parse(brief)]
  const metrics = ['helpIndex', 'formed', 'paired', 'minutes', 'helped']
  const titles = [
    '현재 B세포 통합 지수 합',
    '누적 결합 시작 횟수',
    '현재 결합 수',
    '누적 결합 시간 (쌍·분)',
    '동시 입력을 받은 B세포 수',
  ]
  const colors = ['#6fead2', '#ffc580']
  const times = ['기본 900초', '단축 90초']
  const rows = samples.map((a, i) => {
    const v = a.filter((r) => r.time === 1200)
    return [
      times[i],
      ...['formed', 'paired', 'over600', 'minutes', 'helped', 'helpIndex'].map((k) =>
        fmt(mean(v, k), k === 'helpIndex' ? 2 : 1),
      ),
    ]
  })
  id('labBody').innerHTML =
    '<h4>같은 항원 표지와 인식 조건에서 결합 유지 시간을 바꾸면</h4>' +
    '<p>결합 해리 시간 상수만 900초에서 90초로 줄였습니다. 각 곡선은 시드 42–44의 평균입니다. 시작할 때부터 접촉한 세포를 포함합니다.</p>' +
    '<div class="flex between"><select id="bondVar" aria-label="시간별 지표">' +
    titles.map((t, i) => '<option value="' + i + '">' + t + '</option>').join('') +
    '</select><div class="flex">' +
    times.map((t, i) => '<span style="color:' + colors[i] + '">━ ' + t + '</span>').join('') +
    '</div></div>' +
    '<div id="bondPlot"></div>' +
    table(['20분 종점', '시작', '유지 중', '≥10분', '쌍·분', '동시 입력 B', '통합 지수 합'], rows) +
    '<p>쌍·분은 모든 쌍의 결합 시간을 합친 값입니다. 관찰이 끝날 때 유지 중인 결합도 그때까지의 시간만 셉니다. 통합 지수는 B세포의 CD40과 IL-21 반응 곱의 시간 지연을 반영합니다. 해리 시간 상수는 실제 평균 결합 시간과 다르며 SAP 결핍의 정량적 재현을 뜻하지 않습니다.</p>' +
    '<div class="flex"><button id="briefDl" class="outline">90초 시계열 CSV</button><button id="shortLog" class="outline">90초 결합 CSV</button><button id="runShort" class="outline">초기화 후 90초 조건 시작 ↗</button></div>'
  id('briefDl').onclick = () => save('short.csv', brief)
  id('shortLog').onclick = () => save('short-pairs.csv', briefPairs)
  id('runShort').onclick = () => start({ bondTau: 90 })
  const draw = () => {
    const i = +id('bondVar').value
    const data = samples.map((a) =>
      Array.from({ length: 21 }, (_, m) =>
        mean(
          a.filter((r) => r.time === m * 60),
          metrics[i],
        ),
      ),
    )
    const top = Math.ceil(Math.max(...data.flat()) / 4) * 4 || 4
    const grid = Array.from(
      { length: 5 },
      (_, m) =>
        '<path d="M55 ' +
        (16 + m * 40) +
        'H675" stroke="#293f53"/><text x="47" y="' +
        (21 + m * 40) +
        '" text-anchor="end">' +
        (top * (4 - m)) / 4 +
        '</text><text x="' +
        (55 + 155 * m) +
        '" y="199" text-anchor="middle">' +
        m * 5 +
        '분</text>',
    ).join('')
    const lines = data
      .map(
        (a, i) =>
          '<polyline fill="none" stroke="' +
          colors[i] +
          '" stroke-width="3" stroke-linejoin="round" points="' +
          a.map((v, j) => 55 + j * 31 + ',' + (176 - (160 * v) / top)).join(' ') +
          '"/>',
      )
      .join('')
    id('bondPlot').innerHTML =
      '<svg viewBox="0 0 703 210" role="img" aria-label="' +
      titles[i] +
      '" style="display:block;width:100%;margin:10px 0" font-size="13" fill="#adc2d6">' +
      grid +
      lines +
      '</svg>'
  }
  id('bondVar').onchange = draw
  draw()
}
