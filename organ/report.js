import { $, table, format, pct, save } from '../atlas/utils.js'
import { parseText, csv } from '../atlas/data.js'
import shape from './geometry-check.json' with { type: 'json' }
import results from './results.json' with { type: 'json' }
import audit from './results.csv'
import laws from './laws.csv'
import uA from './unconstrained/long-access-301.csv'
import uS from './unconstrained/long-shuffle-301.csv'
import uU from './unconstrained/long-uniform-301.csv'
import vA from './unconstrained/long-access-302.csv'
import vS from './unconstrained/long-shuffle-302.csv'
import vU from './unconstrained/long-uniform-302.csv'
import a1 from './long-access-301.csv'
import s1 from './long-shuffle-301.csv'
import u1 from './long-uniform-301.csv'
import a2 from './long-access-302.csv'
import s2 from './long-shuffle-302.csv'
import u2 from './long-uniform-302.csv'
const names = {
  access: 'HEV 유입 경로',
  shuffle: '같은 좌표 · B/T 재배정',
  uniform: '경로 독립 무작위',
  zeroPressure: '압력 차 0',
  noAbsorption: '혈관 흡수 0',
  frozen: 'FRC · 피막 고정',
  noAdhesion: '부착력 0',
  moreEntry: '진입 2배 · 이탈 0',
  fine: '1초 간격',
  full: '장축 1 mm · 묶음',
}
const readRuns = (files) =>
  files.flatMap((text) => {
    const { header, rows } = parseText(text)
    return rows.map((r) => Object.fromEntries(header.map((h, j) => [h, j ? r[j] * 1 : r[j]])))
  })
const rows = readRuns([a1, s1, u1, a2, s2, u2])
const original = readRuns([uA, uS, uU, vA, vS, vU])
export function report(open) {
  $('evidence8').innerHTML =
    `<div class="ahead"><div><h1>배치와 조직 역학 검증</h1><p>항원 자극 없는 마우스 림프절 · 252 µm 축소 모형 · 미리 계산한 대조 실험</p></div><div class="act"><button id="early8">10분 CSV</button><button id="long8">6시간 CSV</button></div></div>
 <div class="card"><h2>시드 301의 3D 기록</h2><p>각 시점의 좌표와 농도장, FRC 장력을 다시 확인할 수 있습니다. 3D 하단 시간 기록에서 ‘실시간’을 선택하면 진행하던 계산으로 돌아갑니다.</p>
 <div class="act"><button data-rec="0">초기 상태</button><button data-rec="1">3시간</button><button data-rec="2" class="primary">6시간 결과 열기</button></div>
 <div id="coordsCheck8" style="margin-top:16px"></div><p>저장된 모든 세포 중심에서 피막과 각 혈관 선분까지의 거리를 다시 계산했습니다. 혈관 안쪽 판정은 세포 중심에 적용합니다. FRC 변위는 전체 크기 변화를 제거한 값입니다. 균일하게 늘고 줄어드는 외피가 장축의 99% 아래로 수축하지 않도록 제한했습니다.</p></div>
 <div class="card"><h2>초기 위치와 세포 유형을 독립적으로 정하면 어떻게 될까?</h2>
 <p>각 시드에서 외곽, 혈관, FRC와 세포 수는 같습니다. 두 번째 조건은 첫 번째와 모든 좌표가 같고 B·T 표지만 섞습니다. 세 번째는 DC와 대식세포를 포함해 유입 경로에 따른 배치 편향을 없앱니다.</p>
 <div id="comp8"></div><p>초기 10분 · 시드 301–306의 평균입니다. 동종 이웃 초과는 20 µm 이내 B·T 쌍 중 같은 유형의 비율에서 무작위 혼합 기댓값을 뺀 값입니다. 초기 배치로 인한 차이는 작았습니다.</p></div>
 <div class="card"><div class="split8"><h2>분리된 B세포 밀집 영역은 얼마나 지속됐을까?</h2><label>국소 B 비율<select id="threshold8"><option>65</option><option selected>70</option><option>75</option></select>%</label></div>
 <p>한 행은 한 번의 계산입니다. 아래의 시간은 해당 시점까지 FDC 유사 상태가 있는 두 영역이 연속으로 분리되어 관찰된 기간입니다. 0분에는 최초 검출과 미검출이 모두 포함됩니다.</p>
 <div class="raster8"><div id="map8"></div></div><p><span style="color:#73839a">■ 없음</span>　<span style="color:#729fed">■ 1곳</span>　<span style="color:#af8df7">■ 2곳 이상</span>　<span style="color:#f6a663">■ 최대 영역 80% 이상</span>　<span style="color:#5ce8ce">■ 120분 유지</span></p>
<p id="cursor8" class="data8">10분 간격으로 측정했습니다. 칸을 선택하면 시각별 값을 볼 수 있습니다.</p>
<div id="phase8"></div><p>12 µm 간격의 관측점에서 반경 32 µm에 B세포 50개 이상을 요구합니다. 크기·구형성·주변 대비 기준을 통과한 영역에 FDC 상태량 0.5 이상의 기질세포가 있는지 검사합니다. 두 개가 겹치지 않고 같은 쌍으로 120분 이상 지속되면 모형 내 유지 기준을 충족합니다. 검출 결과를 운동 방정식에 사용하지 않습니다.</p>
 <p>경과 시간과 검출 기준에 따라 결과가 달라집니다. 혈관 분지와 유입구 배치에 대칭성이 있고 형태를 고정한 대조만 있으므로, 소포 수와 위치의 생체 예측에는 독립적인 마우스 3D 표본과 추가 시드가 필요합니다.</p></div>
 <div class="card"><h2>세포 겹침을 제한했을 때</h2>
<p>두 차례 밀어낸 뒤에도 중심 거리가 기준 반지름 합의 72% 미만이면 해당 이동을 되돌립니다. 시드·초기 조건은 그대로 두고 이 추가 제한을 켠 결과와 끈 결과를 비교합니다. 결과가 바뀌면 소포 유지 판정이 접촉 처리에 민감하다는 뜻입니다.</p>
<div id="sensitivity8"></div>
<p>두 조건의 최대 겹침은 10분 간격으로 저장한 값 중 최댓값입니다. 겹침은 1에서 중심 거리를 두 반지름의 합으로 나눈 값을 뺀 수치입니다. ‘제한 후’가 현재 모형입니다.</p></div>
<div class="card"><div class="split8"><h2>물리량 대조 · 10분</h2><button id="laws8">유동·확산 검산 CSV</button></div><div id="physics8"></div>
 <p>첫 행은 6개 시드의 평균이며 나머지는 시드 301입니다. 유량은 µm³/s, FRC 변위는 팽창분을 뺀 µm입니다. 오차는 전체 계산 중 유입과 유출·흡수 합의 최대 상대 차이입니다. 이 지표는 유량 보존만 검사합니다.</p></div>
 <div class="two8"><div class="card"><h2>계산에 넣은 구조</h2><p>피막과 문이 있는 마우스 림프절 형상에 수입·수출 림프관, 피막하동과 수질동, 혈관 가지와 HEV 12개를 지정했습니다. B·T 구역, FDC 중심과 소포 수는 입력하지 않았습니다. 1 mm 옵션에서는 한 입자가 약 62.5개 세포를 대표합니다.</p><p>유동은 준정상 Stokes–Brinkman 근사입니다. 30초마다 밀도와 FRC 장력으로 투과도를 갱신합니다. 흡수는 혈관 주변의 압력 비례 항입니다. 실제 혈관 내 순환이나 세밀한 림프동 판막은 풀지 않습니다.</p></div>
 <div class="card"><h2>해석 범위</h2><p>FRC 연결의 길이와 장력은 변하되 연결 상대는 고정합니다. 피막은 전체적으로 확대·축소합니다. 세포는 일부 겹칠 수 있는 탄성 입자입니다. 속도는 2초 변위 기준이어서 관측 간격에 민감합니다.</p><p>조직의 확산·흐름과 단백질 내부의 분자 운동은 서로 다른 규모에서 계산합니다. 개별 신호는 가설적 상대량입니다. 이 모형은 항원 유도 분화, 생체 인산화 또는 임상 결과를 검증하지 않았습니다.</p></div></div>
 <p>참고　<a href="https://doi.org/10.1089/lrb.2015.0028">마우스 림프 유동</a>　<a href="https://doi.org/10.4049/jimmunol.1700377">케모카인 수송</a>　<a href="https://doi.org/10.1038/s41590-022-01257-4">FRC 역학</a>　<a href="https://doi.org/10.1038/s41590-022-01272-5">조직 팽창</a>　<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173778">공간·단일세포 자료</a></p>`
  $('coordsCheck8').innerHTML = table(
    ['경과', '장축', '초기 대비 부피', '세포 수', '피막 밖 중심', '혈관 안 중심', 'FRC 평균 변위'],
    shape.map((q) => [
      q.seconds / 3600 + '시간',
      format(q.length_um) + ' µm',
      pct(q.volumeRatio),
      format(q.N),
      q.outsideCenters,
      q.bloodLumenCenters,
      format(q.meanNonAffine_um) + ' µm',
    ]),
  )
  $('comp8').innerHTML = table(
    ['초기 배치', 'HEV 10 µm 이내', '동종 이웃 초과', '변위 속도 µm/min', '국소 유속 µm/s'],
    results
      .slice(0, 3)
      .map((q) => [
        names[q.arm],
        pct(q.nearHEV),
        q.within20_pp.toFixed(3) + ' %p',
        format(q.speed_um_min),
        q.flow_um_s.toFixed(4),
      ]),
  )
  $('physics8').innerHTML = table(
    ['조건', '유입', '유출', '흡수', '최대 오차', '부피', 'FRC 변위'],
    results
      .filter((v, i) => i === 0 || i >= 3)
      .map((q) => [
        names[q.arm],
        format(q.inflow),
        format(q.outflow),
        format(q.absorption),
        q.maxBalance.toExponential(2),
        pct(q.volume),
        format(q.displacement_um),
      ]),
  )
  function refresh() {
    const rr = rows.filter((x) => x.cut === +$('threshold8').value)
    const chart = $('map8')
    chart.replaceChildren()
    function append(text) {
      const label = document.createElement('span')
      label.textContent = text
      chart.append(label)
    }
    append('경과 시간')
    for (let j = 0; j <= 36; j++) append(j % 6 === 0 ? j / 6 + 'h' : '')
    for (const s of [301, 302])
      for (const init of ['access', 'shuffle', 'uniform']) {
        append(s + ' · ' + names[init])
        for (const r of rr.filter((x) => x.seed === s && x.init === init)) {
          const b = document.createElement('button')
          b.style.background = r.stable
            ? '#5ce8ce'
            : r.giant
              ? '#f6a663'
              : r.count >= 2
                ? '#af8df7'
                : r.count
                  ? '#729fed'
                  : '#364454'
          b.title =
            s +
            ' · ' +
            names[init] +
            ' · ' +
            r.time_s / 60 +
            '분　밀집 ' +
            r.count +
            '곳　후보 ' +
            r.candidate +
            '곳　최대 비중 ' +
            pct(r.share) +
            '　연속 분리 ' +
            r.minutes +
            '분'
          b.setAttribute('aria-label', b.title)
          b.onfocus =
            b.onpointerenter =
            b.onclick =
              () => {
                $('cursor8').textContent = b.title
              }
          chart.append(b)
        }
      }
    $('sensitivity8').innerHTML = table(
      [
        '시드',
        '배치',
        '최대 겹침 · 전',
        '최대 겹침 · 후',
        '연속 분리 · 전',
        '연속 분리 · 후',
        '판정 변화',
      ],
      rr
        .filter((r) => r.time_s === 21600)
        .map((q) => {
          const same = (r) => r.seed === q.seed && r.init === q.init && r.cut === q.cut
          const first = original.filter(same)
          const before = first.at(-1)
          const peak = (arr) => pct(Math.max(...arr.map((r) => r.maxOverlap)))
          return [
            q.seed,
            names[q.init],
            peak(first),
            peak(rr.filter(same)),
            before.minutes + '분',
            q.minutes + '분',
            before.stable === q.stable ? '동일' : '변화',
          ]
        }),
    )
    $('phase8').innerHTML = table(
      [
        '시드',
        '배치',
        '3시간 · 밀집 수',
        '6시간 · 밀집 수',
        '최대 영역 비중',
        '연속 분리',
        '120분 유지',
      ],
      rr
        .filter((r) => r.time_s === 21600)
        .map((q) => {
          const mid = rr.find((v) => v.seed === q.seed && v.init === q.init && v.time_s === 10800)
          return [
            q.seed,
            names[q.init],
            mid.count,
            q.count,
            pct(q.share),
            q.minutes + '분',
            q.stable ? '충족' : '미충족',
          ]
        }),
    )
  }
  $('laws8').onclick = () => save('organ-laws.csv', laws)
  $('threshold8').onchange = refresh
  refresh()
  $('early8').onclick = () => save('organ-10min.csv', audit)
  $('long8').onclick = () =>
    save('organ-6h.csv', csv([Object.keys(rows[0]), ...rows.map(Object.values)]))
  for (const e of document.querySelectorAll('[data-rec]')) e.onclick = () => open(e.dataset.rec)
}
