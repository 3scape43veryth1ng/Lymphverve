import check from './examples/check.csv' with { type: 'text' }
import extra from './examples/followup.csv' with { type: 'text' }
import { deform } from '../mouse/flow.js'
import positions from './examples/centers.csv' with { type: 'text' }
import boundary from './examples/boundary.csv' with { type: 'text' }
import otherCenters from './examples/boundary_centers.csv' with { type: 'text' }
import { arms, names, followups, followNames, boundaries, boundaryNames } from './arms.js'
import { atlas, phenotypes, markers } from './stroma.js'
import refs from './sources.json' with { type: 'json' }
import table from './examples/end.csv' with { type: 'text' }
import series from './examples/series.csv' with { type: 'text' }
import profiles from './examples/profiles.csv' with { type: 'text' }
import xen from './xenium.csv' with { type: 'text' }
import sensitivity from './spatial_audit.csv' with { type: 'text' }
import geofile from './geomx.csv' with { type: 'text' }
import snaps from './examples/snapshots.json' with { type: 'json' }
const id = (x) => document.getElementById(x)
const options = (labels, i = 0) =>
  labels
    .map((x, j) => '<option value="' + j + '" ' + (i === j ? 'selected' : '') + '>' + x + '</option>')
    .join('')
const average = (rows, k) => rows.reduce((s, r) => s + r[k], 0) / rows.length
const median = (a, k) => {
  const v = a.map((r) => r[k]).sort((x, y) => x - y)
  return v[v.length >> 1]
}
const fmt = (v, k = 2) => (Number.isFinite(v) ? v.toFixed(k) : '—')
const link = (s, u) => '<a target="_blank" rel="noreferrer" href="' + u + '">' + s + ' ↗</a>'
export function parse(data) {
  const [head, ...rows] = data.trim().split(/\r?\n/),
    keys = head.split(',')
  return rows.map((s) =>
    Object.fromEntries(s.split(',').map((v, k) => [keys[k], v === '' ? null : isNaN(+v) ? v : +v])),
  )
}
const results = parse(table),
  time = parse(series),
  sims = parse(profiles),
  observed = parse(xen),
  keys = Object.keys(arms)
export function samplesFor(defaults) {
  return [2, 9, 3, 4, 5, 6, 7, 8, 1].map((i) => {
    const arm = keys[i],
      key = Object.keys(arms[arm])[0],
      value = arms[arm][key]
    const rows = time
      .filter((r) => r.arm === arm || r.arm === 'atlas')
      .map(({ arm: a, ...r }) => ({
        arm: a === arm ? 'B' : 'A',
        key,
        value: a === arm ? value : defaults[key],
        ...r,
      }))
    return {
      settings: { config: defaults, key, value, seconds: 1200, count: 5, initialCells: null },
      label: names[i],
      rows,
    }
  })
}
const cells = (arr) => arr.map((x) => '<td>' + x + '</td>').join('')
const tr = (a) => '<tr>' + cells(a) + '</tr>'
const grid = (h, rows) =>
  '<div class="tabScroll"><table><tr>' +
  h.map((x) => '<th>' + x + '</th>').join('') +
  '</tr>' +
  rows.map(tr).join('') +
  '</table></div>'
const note =
  '<p class="muted">연구팀이 제공한 공개 자료를 재분석한 결과입니다. 원본 좌표는 모형의 시작 위치와 분비 위치에 사용하지 않았습니다.</p>'
export function sources(el, save) {
  el.innerHTML =
    '<h4>마우스 기질세포의 아형별 평균 발현</h4><p>Rodda 등 · GSE112903의 유전자 16,773개, 세포군 9종 중 계산에 사용한 4개 군입니다. 표는 공개된 평균 발현 척도입니다. 색은 열별 상대값입니다.</p>' +
    grid(
      ['아형', ...markers],
      phenotypes.map((p) => [
        p,
        ...markers.map(
          (k) =>
            '<span class="heat" style="background:rgba(54,211,187,' +
            (0.04 + (0.37 * atlas.atlas[p][k]) / Math.max(...phenotypes.map((h) => atlas.atlas[h][k]))) +
            ')">' +
            fmt(atlas.atlas[p][k], 3) +
            '</span>',
        ),
      ]),
    ) +
    '<p>' +
    link(
      '공개 평균표 생성 코드',
      'https://github.com/rnabioco/antigen-tracking/blob/ecf998a923d455a1fcb25464415a3b78230885c8/ref/ref_lymphnodestromal.R',
    ) +
    '</p>' +
    '<h4>GeoMx WTA · 영역별 RNA 시퀀싱</h4><p>94개 영역 중 주 분석에 필요한 표지가 모두 있는 90개 영역을 사용했습니다. 영역별 B 표지와 T 표지 로그 점수 차이의 상위 23개와 하위 23개를 비교했습니다. 혼합 영역에서 얻은 차이를 분비량에 간접 반영하는 가정은 별도 대조로 점검합니다.</p>' +
    grid(
      ['유전자', '상위 중앙값', '하위 중앙값', '비율', '순위 상관 ρ'],
      markers
        .slice(0, 3)
        .map((k) => [k, ...['high', 'low', 'ratio', 'rho'].map((a) => fmt(atlas.spatial[k][a], 3))]),
    ) +
    note +
    '<p>표본군에 따라 Cxcl13의 상·하위 비가 달랐습니다. 3주군 2.06, 6주군 1.35, 6주·3주군 0.84, 미자극군 0.73입니다. 미자극군은 7개 영역뿐입니다. 통합값을 정상 생쥐의 분비율로 해석할 수 없습니다.</p><div class="flex"><button class="outline" id="getGeom">영역 통계 CSV</button><button class="outline" id="getAudit">그룹별 분석 CSV</button></div><h4 style="margin-top:24px">연구 근거와 적용 범위</h4>' +
    refs
      .map(
        ([s, title, u, body]) =>
          '<details><summary>' +
          s +
          '</summary><p>' +
          link(title, u) +
          '</p><p>' +
          body +
          '</p></details>',
      )
      .join('')
  id('getAudit').onclick = () => save('spatial_audit.csv', sensitivity)
  id('getGeom').onclick = () => save('geomx.csv', geofile)
}
export const logic = `<div class="group">
<div class="panel"><h4>시작 조건</h4>모든 기질세포는 Ccl19lo TRC에 해당하는 발현 프로필에서 출발합니다. 초기 FDC는 0개입니다. 피막과 혈관은 주어지지만 B세포나 MRC에 지정한 위치가 없습니다. 모든 기질세포에 동일한 상태 전이 규칙을 적용합니다.</div>
<div class="panel"><h4>국소 되먹임</h4>주변 B세포와 CXCR5 점유율에 따라 LT 입력이 변합니다. LT·TNF 대리 신호가 유지되면 MRC 유사 상태의 일부가 FDC 유사 상태로 이동합니다. 아형별 표지 발현과 국소 분비가 이동을 바꿉니다. 상태 가중치는 가설이며 실제 계통이나 분화 확률이 아닙니다.</div>
<div class="panel"><h4>기본 조건과 민감도 분석</h4>기본 분비 배율은 1입니다. 2배와 4배는 FDC 가중치에 비례해 CXCL13 출력을 추가로 높이는 가설입니다. 실측 배율이 아닙니다. 분비 재배정은 같은 시점의 출력을 다른 FRC로 옮깁니다. FDC 성숙을 꺼도 기존의 FDC 가중치는 서서히 줄어듭니다. v2로 바꾸면 기질 상태를 초기화합니다. v2 비교는 기존 한 종류의 FRC 규칙을 사용합니다.</div>
<div class="panel"><h4>판정과 범위</h4>40 µm 내 이웃이 B세포 12개 이상이며 B 비율 70% 이상인 B세포를 연결합니다. 핵심 B세포 30개 이상, 3D 형태, 주변보다 B 비율이 12%p 이상 높은 집단을 후보로 봅니다. 2분 간격 3회 연속 중심이 각 45 µm 이내이면 지속 후보입니다. 이후 FDC 인접 여부를 봅니다. 배중심 형성이나 생체 검증을 뜻하지 않습니다.</div>
<div class="panel"><h4>FDC 해석</h4>FDC 가중치가 50% 이상인 기질세포를 FDC 유사로 분류합니다. 20분 기본 조건에서 전체 FRC의 56%에 이릅니다. 모든 FRC의 성숙 가능성을 열어 둔 영향이므로, FDC가 가깝다는 사실만으로 소포의 기능을 판단할 수 없습니다.</div><div class="panel"><h4>제약</h4>세포 수·속도·분화 시간과 기계적 계수는 가정값입니다. 개별 내피세포, 세포 증식과 사멸, 항원 선택은 생략했습니다. Fos 등은 신호 반응 지수입니다. 사람 자료는 참조로 분리했습니다. 실제 림프절의 절대 유량이나 성장 속도를 재현하지 않습니다.</div></div>`
function plot(el, shot, rotation = 0) {
  const g = el.getContext('2d'),
    w = el.width,
    h = el.height,
    s = h / 845
  const P = ([x, y, z]) => [w / 2 + s * (x * Math.cos(rotation) + z * Math.sin(rotation)), h / 2 + s * y]
  g.clearRect(0, 0, w, h)
  for (const [t, x, y, z, v] of shot.cells) {
    const [u, a] = P([x, y, z])
    const hot = t === 5 && v >= 50
    g.fillStyle = t === 0 ? '#53daca50' : t === 1 ? '#b395fff5' : hot ? '#ffc167da' : '#8bb19f44'
    g.beginPath()
    g.arc(u, a, hot ? 3.8 : t === 1 ? 2.8 : 2, 0, Math.PI * 2)
    g.fill()
  }
  for (const r of shot.objects) {
    const [x, y] = P([r.x, r.y, r.z])
    g.lineWidth = 2.5
    g.setLineDash(r.streak >= 3 ? [] : [5, 6])
    g.strokeStyle = r.streak >= 3 ? '#72ffe1' : '#fff3c1'
    g.beginPath()
    g.arc(x, y, s * r.R, 0, Math.PI * 2)
    g.stroke()
  }
  g.setLineDash([])
  g.fillStyle = '#b3c2d9'
  g.fillRect(16, h - 18, 100 * s, 2)
  g.font = '18px sans-serif'
  g.fillText('100 µm', 16, h - 25)
}
export function study(open, save, start, idx = 0, k = 0) {
  open(
    'B세포 소포 검증',
    `<div class="dlgTabs">${['3D 결과', '전체 대조', '공간 RNA 비교', '검출 기준', '추가 검증', '형성 위치'].map((v, i) => '<button class="' + (k === i ? 'active' : '') + '">' + v + '</button>').join('')}</div>
 <div id="chooseRow" class="flex between"><select id="chosen" aria-label="저장된 실험 조건">${options(names, idx)}</select><span class="muted">4,000개 · 20분 · 시드 42–46</span></div><div id="auditBody"></div>
 <div id="armActions" class="flex end"><button id="dlAll" class="outline">주 분석 60회 CSV</button><button class="primary" id="startArm">이 조건으로 새 실행</button></div><p class="muted">새 실행을 누르면 현재 상태와 사용자 좌표를 지우고 시드 42로 시작합니다. 필요한 결과를 먼저 내보내세요.</p>`,
    true,
    'study',
  )
  document
    .querySelectorAll('.dlgTabs button')
    .forEach((b, i) => (b.onclick = () => study(open, save, start, idx, i)))
  id('dlAll').onclick = () => save('experiments.csv', table)
  id('chosen').onchange = (e) => study(open, save, start, +e.target.value, k)
  id('startArm').onclick = () => start(arms[keys[idx]])
  const box = id('auditBody'),
    key = keys[idx],
    r = results.filter((x) => x.arm === key)
  const mean = (field) => fmt(average(r, field))
  if (k >= 4) {
    id('chooseRow').remove()
    id('armActions').nextElementSibling.remove()
    id('armActions').remove()
    if (k === 5) return positionAudit(box, save, start, idx)
    const follow = parse(extra),
      second = parse(check)
    const overview = (data, codes, labels, rerun = false) =>
      grid(
        ['조건', '발생 / 5', '평균 지속', '엄격', '순열 초과 / 5', 'B 주변 B %p', 'FDC 유사 %'],
        codes.map((code, i) => {
          const a = data.filter((x) => x.arm === code && x.time === 1200)
          return [
            rerun
              ? '<button class="textBtn" data-follow="' + code + '">' + labels[i] + ' ↗</button>'
              : labels[i],
            a.filter((x) => x.persistent > 0).length,
            fmt(average(a, 'persistent'), 1),
            fmt(average(a, 'strict'), 1),
            a.filter((x) => x.persistent > x.nullMax).length,
            fmt(average(a, 'b_pp')),
            code === 'v2' ? '—' : fmt((100 * average(a, 'fdc')) / average(a, 'frc'), 1),
          ]
        }),
      )
    box.innerHTML =
      '<h4>추가 시드 101–105 · 15회</h4><p>주 분석에서 사용하지 않은 초기 배치 5개로 세 조건을 다시 계산했습니다. 10분에는 세 조건 모두 지속 후보가 없었습니다. 아래 표는 20분의 결과입니다.</p>' +
      overview(second, ['v2', 'atlas', 'gain4'], [names[1], names[0], names[2]]) +
      '<p>처음 5개와 추가 5개를 합치면 이전 v2는 5/10, 새 기본은 6/10, 4배 가설은 10/10에서 지속 후보가 관찰됐습니다. 엄격한 기준에서는 각각 3/10, 2/10, 8/10입니다. 순열 초과는 최종 지속 후보 수가 99회 순열의 최댓값보다 큰 실행 수입니다. 독립된 동물 자료를 이용한 검증은 아닙니다.</p><button class="outline" id="checkDl">추가 시드 CSV</button>' +
      '<h4>분비 위치와 성숙 조건 · 후속 15회</h4><p>시드 42–46에서 기질세포의 TNF 대리 입력을 절반으로 낮추거나, CXCL13의 추가 분비량만 모든 FRC에 균등하게 나눴습니다. 추가분을 재분배할 때 같은 상태의 총량은 보존됩니다. 이후 궤적과 총량은 달라질 수 있습니다.</p>' +
      overview(follow, Object.keys(followups), followNames, true) +
      '<p class="muted">비교할 기본 조건과 4배 가설의 평균 지속 후보는 각각 1.0개와 3.2개입니다. TNF 지지를 낮추면 분류 기준에 못 미치는 FDC 가중치도 추가 분비에 기여합니다. 성숙 신호와 분비 배율은 가정값입니다. 위 조건을 누르면 현재 실행과 사용자 초기 좌표가 초기화되고 시드 42로 새로 시작합니다.</p><button class="outline" id="extraDl">후속 대조 CSV</button>'
    id('checkDl').onclick = () => save('check.csv', check)
    id('extraDl').onclick = () => save('followup.csv', extra)
    box
      .querySelectorAll('[data-follow]')
      .forEach((b) => (b.onclick = () => start(followups[b.dataset.follow])))
  } else if (k === 0) {
    box.innerHTML = `<div class="readouts"><div>지속 후보가 있는 실행<strong>${r.filter((x) => x.persistent > 0).length} / 5</strong></div><div>평균 지속 후보<strong>${mean('persistent')}개</strong></div><div>B 주변 B 구성비 차이<strong>${mean('b_pp')} %p</strong></div></div>
   <div id="views">${[0, 10, 20].map((t) => '<div><span>' + t + '분</span><canvas width="500" height="520"></canvas></div>').join('')}</div>
   <div class="flex between"><span style="color:#c1a7ff">● B세포</span><span style="color:#55dbd2">● T세포</span><span style="color:#ffc169">● FDC 유사</span><label>회전　<input id="rotateViews" type="range" min="-180" max="180" value="0"></label></div>
   <p>시드 42의 B·T세포와 기질세포를 3D에서 투영했습니다. 점선은 한 시점의 후보, 실선은 4분 이상 지속된 후보입니다. 위치 검출은 B·T세포만 사용합니다. 아래 표는 20분 시점입니다.</p>
   ${grid(
     ['시드', '후보', '지속', 'FDC 인접 지속', '순열 최댓값', 'B 주변 B %p'],
     r.map((x) => [x.seed, x.candidate, x.persistent, x.fdcNear, x.nullMax, fmt(x.b_pp)]),
   )}
   <p class="muted">기본 배율은 1입니다. 2배와 4배는 가설 검사용입니다. ${key === 'v2' ? 'v2에는 FDC 상태 변수가 없습니다.' : 'FDC 유사 상태가 전체 FRC의 ' + fmt((100 * average(r, 'fdc')) / average(r, 'frc'), 1) + '%입니다. 인접만으로 기능적 소포를 판정할 수 없습니다.'}</p>`
    const draw = () =>
      document
        .querySelectorAll('#views canvas')
        .forEach((c, i) => plot(c, snaps[key + i * 600], (+id('rotateViews').value * Math.PI) / 180))
    draw()
    id('rotateViews').oninput = draw
  } else if (k === 1) {
    box.innerHTML =
      '<p>각 조건의 5회 평균입니다. 지속 후보가 한 개 이상인 시드 수와 후보 검출 기준을 바꾼 결과를 함께 표시합니다.</p>' +
      grid(
        ['조건', '발생 / 5', '완화', '기본', '엄격', 'B 주변 B %p', 'FDC 유사 수'],
        keys.map((arm, i) => {
          const a = results.filter((x) => x.arm === arm)
          return [
            (key === arm ? '● ' : '') + names[i],
            a.filter((x) => x.persistent > 0).length,
            ...['loose', 'persistent', 'strict', 'b_pp', 'fdc'].map((f) =>
              fmt(average(a, f), f === 'b_pp' ? 2 : 1),
            ),
          ]
        }),
      ) +
      '<p class="muted">FDC 인접은 인과성의 증거가 아닙니다. 이전 v2에는 FDC 상태 변수가 없었습니다. 시간별 비교는 상단 실험 비교에서 확인합니다.</p><button id="allSeries" class="outline">2분 간격 CSV</button>'
    id('allSeries').onclick = () => save('time.csv', series)
  } else if (k === 2) {
    box.innerHTML =
      '<p>마우스 Xenium의 11개 시야 중앙값과 모형 5회 중앙값입니다. T·B세포 쌍의 양 끝에서 각 유형의 동종 이웃 비율과 전체 구성비 차이를 %p로 계산했습니다.</p>' +
      grid(
        ['거리 µm', '실측 B', '모형 B', '실측 T', '모형 T'],
        [30, 45, 75, 150].map((d) => {
          const a = observed.filter((x) => x.r_um === d),
            b = sims.filter((x) => x.r === d && x.arm === key)
          return [d, ...['b_pp', 't_pp'].flatMap((f) => [fmt(median(a, f)), fmt(median(b, f))])]
        }),
      ) +
      '<p>Xenium은 표적 RNA 영상 분석입니다. 저자 세포 유형을 사용했습니다. 총 981,557개 기록 중 좌표가 없는 시야 1개를 제외했습니다. 시야는 서로 독립인 동물 11마리를 뜻하지 않습니다.</p><p>모형에서는 20 µm 간격으로 조직을 나눠 같은 층에 있는 쌍만 평면 거리로 집계했습니다. 절편 두께·세포 밀도·림프절 크기·면역 상태가 달라 방향과 규모를 비교하는 용도입니다. GeoMx와 같은 연구에서 얻은 참조입니다.</p><button class="outline" id="xenDl">Xenium 요약 CSV</button>'
    id('xenDl').onclick = () => save('xenium.csv', xen)
  } else
    box.innerHTML =
      logic +
      '<p>핵심 세포의 80%를 포함하는 반지름이 20–100 µm이고 3축 분산의 정규화 행렬식이 0.10 이상이어야 합니다. 완화 기준은 10개·65%·24개, 엄격 기준은 14개·75%·36개입니다. 각 시드에서 해부 구조별 세포 수를 유지하며 99회 유형을 섞어 마지막 세 시점의 지속 후보를 다시 계산했습니다.</p>'
}

function positionAudit(box, save, start, initial) {
  const codes = [...keys, ...Object.keys(boundaries)],
    titles = [...names, ...boundaryNames]
  const pool = parse(positions).concat(parse(otherCenters)),
    trials = results.concat(parse(boundary))
  const cohort = (a) => pool.filter((x) => x.arm === a)
  const paint = ['#60ddc7', '#ffba78', '#ad9aef', '#78b5fc', '#ee87a5']
  const getMedian = (rows, name) => {
    if (!rows.length) return '—'
    const a = rows.map((x) => x[name]).sort((x, y) => x - y),
      i = Math.floor(a.length / 2)
    return fmt(a.length % 2 ? a[i] : (a[i] + a[i - 1]) / 2, 1)
  }
  const draw = (code) => {
    const centers = cohort(code)
    const view = (axis) => {
      let edge = []
      for (let i = -50; i <= 50; i++) {
        const v = i / 50,
          r = Math.sqrt(1 - v * v)
        const a = deform(-r, v, 0),
          b = deform(r, v, 0)
        edge.push([axis === 'x0' ? a[0] : -198 * r, a[1], axis === 'x0' ? b[0] : 198 * r])
      }
      const points = [...edge.map(([x, y]) => [x, y]), ...edge.reverse().map(([, y, z]) => [z, y])]
      return (
        '<svg viewBox="-340 -390 680 780"><polygon points="' +
        points.map((a) => a.join(',')).join(' ') +
        '" fill="#102a39" stroke="#477485" stroke-width="3"/>' +
        centers
          .map(
            (c) =>
              '<circle cx="' +
              c[axis] +
              '" cy="' +
              c.y0 +
              '" r="12" fill="' +
              paint[c.seed - 42] +
              '" stroke="#081722" stroke-width="3"><title>시드 ' +
              c.seed +
              ' · 핵심 B ' +
              c.core +
              '개</title></circle>',
          )
          .join('') +
        '<text x="-321" y="-334" font-size="33" fill="#99b4cc">' +
        (axis === 'x0' ? 'X · Y' : 'Z · Y') +
        '</text></svg>'
      )
    }
    id('wherePlot').innerHTML =
      view('x0') +
      view('z0') +
      '<div class="radial">' +
      [42, 43, 44, 45, 46]
        .map(
          (seed, i) =>
            '<div><span>' +
            seed +
            '</span><b>' +
            centers
              .filter((c) => c.seed === seed)
              .map(
                (o) =>
                  '<em title="' +
                  fmt(o.radial, 3) +
                  '" style="background:' +
                  paint[i] +
                  ';left:' +
                  o.radial * 100 +
                  '%"></em>',
              )
              .join('') +
            '</b></div>',
        )
        .join('') +
      '<div class="flex between"><span>중심 0</span><span>피막 1</span></div></div>'
    id('placeNote').textContent = centers.length
      ? '지속 후보 ' +
        centers.length +
        '개 · 중심의 반경 백분위 중앙값 ' +
        getMedian(centers, 'b_percentile') +
        ' · 핵심 B세포 중앙값 ' +
        getMedian(centers, 'core') +
        '개'
      : '이 조건에서 20분 시점의 지속 후보가 없습니다.'
  }
  box.innerHTML =
    '<div class="flex between"><select id="positionChoice" aria-label="위치 비교 조건">' +
    options(titles, initial) +
    '</select><span>20분 · 시드 42–46</span></div><div id="wherePlot"></div><p id="placeNote"></p><p>점은 각 시드의 지속 후보 중심입니다. 조직 팽창을 되돌려 같은 피막에 겹쳤습니다. 백분위는 각 후보보다 안쪽에 있는 같은 실행의 B세포 비율입니다. 위치는 검출이 끝난 뒤 계산합니다.</p>' +
    '<h4>경계 조건의 영향 · 추가 20회</h4><p>FDC 분비 4배 가설을 기준으로 압력 차, HEV 유입 및 림프동 유출, 피막하동의 ACKR4 제거 효과를 껐습니다. 피막 모양과 세포 운동, 확산은 유지됩니다. 세 효과를 모두 끄면 후보 수는 비슷했지만 상대적인 위치가 안쪽으로 이동했습니다.</p>' +
    grid(
      ['조건', '발생 / 5', '평균 지속', '총 후보¹', '반경 백분위', 'B 주변 B %p'],
      ['gain4', ...Object.keys(boundaries)].map((k, i) => {
        const a = trials.filter((v) => v.arm === k && v.time === 1200),
          c = cohort(k)
        return [
          i
            ? '<button class="textBtn" data-edge="' + k + '">' + boundaryNames[i - 1] + ' ↗</button>'
            : '4배 기준',
          a.filter((x) => x.persistent).length,
          fmt(average(a, 'persistent'), 1),
          c.length,
          getMedian(c, 'b_percentile'),
          fmt(average(a, 'b_pp')),
        ]
      }),
    ) +
    '<p class="muted">¹ 5회에 걸친 지속 후보 합계입니다. 백분위는 후보별 중앙값입니다. 후보들은 독립 표본이 아닙니다. 표의 조건을 누르면 사용자 좌표와 실행 상태가 초기화되며 시드 42에서 시작합니다.</p><div class="flex"><button class="outline" id="boundaryDl">경계 대조 CSV</button><button class="outline" id="placesDl">지속 후보 중심 CSV</button></div>'
  draw(codes[initial])
  id('positionChoice').onchange = (e) => draw(codes[+e.target.value])
  box
    .querySelectorAll('[data-edge]')
    .forEach((b) => (b.onclick = () => start(boundaries[b.dataset.edge])))
  id('boundaryDl').onclick = () => save('boundary.csv', boundary)
  id('placesDl').onclick = () =>
    save('centers.csv', positions.trim() + '\n' + otherCenters.trim().split('\n').slice(1).join('\n'))
}
