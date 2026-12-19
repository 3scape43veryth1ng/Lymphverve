import confirmation from './results/confirmation.csv' with { type: 'text' }
import { Scene, colors, fateColors } from './scene.js'
import { design, arms, seeds } from './design.js'
import { labels, fateLabels } from './model.js'
import { reference, packing, mean, median } from './tissue.js'
import study from './results/web.json' with { type: 'json' }
import endpoints from './results/end.csv' with { type: 'text' }
const id = (k) => document.getElementById(k)
const on = (k, f) => (id(k).onclick = f)
const fmt = (x, d = 1) => Number(x).toFixed(d)
const int = (x) => x.toLocaleString('en-US')
const dot = (color, s) => '<span><i class="dot" style="background:' + color + '"></i>' + s + '</span>'
const row = (k, v) => '<div class="row"><span>' + k + '</span><b>' + v + '</b></div>'
const clock = (t) => [Math.floor(t / 60), t % 60].map((v) => String(v).padStart(2, '0')).join(':')
const options = (list) => list.map(([v, s]) => '<option value="' + v + '">' + s + '</option>').join('')
const table = (h, rows) =>
  '<div class="scroll"><table><tr>' +
  h.map((a) => '<th>' + a + '</th>').join('') +
  '</tr>' +
  rows.map((r) => '<tr>' + r.map((a) => '<td>' + a + '</td>').join('') + '</tr>').join('') +
  '</table></div>'
const csv = (rows) =>
  [Object.keys(rows[0]).join(','), ...rows.map((r) => Object.values(r).join(','))].join('\n')
function save(name, text) {
  const a = document.createElement('a')
  a.href = URL.createObjectURL(new Blob([text], { type: 'application/octet-stream' }))
  a.download = name
  a.click()
  setTimeout(() => URL.revokeObjectURL(a.href), 5000)
}
function saveCSV(name, rows) {
  if (!rows.length) {
    id('notice').textContent = '이 실행에는 아직 해당 사건이 없습니다.'
    return
  }
  save(name + '.csv', '\ufeff' + csv(rows))
}
const workerURL = URL.createObjectURL(new Blob([id('worker').textContent], { type: 'text/javascript' }))
let worker,
  F,
  G,
  arm = 'm_rest',
  playing = false,
  target = 600,
  waiting = false,
  timer,
  selected = null,
  historyCell = null
const scene = new Scene(id('view'), select)
const explain = () => {
  const a = id('arm').value
  const pulse = design[a][1].pulse !== 0
  id('timing').disabled = !pulse
  id('explain').textContent = pulse
    ? '처음에는 모든 림프구가 미경험 상태입니다. 선택한 시점부터 45분간 가상 항원이 들어옵니다.'
    : '미경험 B·T세포를 혼합합니다. 항원은 들어오지 않습니다.'
  const changed =
    G &&
    (arm !== id('source').value + a ||
      +id('seed').value !== G.cfg.seed ||
      (pulse && +id('timing').value !== G.cfg.stim))
  id('pending').textContent = changed ? '변경한 조건은 새 실행부터 적용됩니다.' : ''
}
id('arm').innerHTML = options(Object.entries(design).map(([k, [s]]) => [k, s]))
id('seed').innerHTML = options([...seeds, 201, 202, 203, 204, 205, 206].map((k) => [k, k]))
for (const k of ['source', 'arm', 'seed', 'timing']) id(k).onchange = explain
function play(flag, until = 600) {
  clearTimeout(timer)
  playing = flag
  target = until
  id('play').textContent = flag ? 'Ⅱ' : '▶'
  id('play').ariaLabel = flag ? '일시 정지' : '재생'
  if (flag && !waiting && F) advance()
}
function advance() {
  if (!F || F.time >= target) {
    play(false)
    return
  }
  if (waiting) return
  waiting = true
  const n = Math.min(+id('speed').value, target - F.time)
  worker.postMessage({ action: 'step', n, id: selected })
}
function fail(message) {
  play(false)
  id('busy').hidden = false
  id('busy').textContent = '실행 오류 · ' + message
}
function start(again = false) {
  play(false)
  const cfg = again && G ? G.cfg : null
  if (!cfg) arm = id('source').value + id('arm').value
  if (!cfg) mode(0)
  const opt = cfg ?? {
    ...arms[arm][1],
    seed: +id('seed').value,
    stim: arms[arm][1].pulse === 0 ? 240 : +id('timing').value,
  }
  worker?.terminate()
  waiting = true
  worker = new Worker(workerURL)
  F = G = scene.geometry = scene.frame = null
  selected = historyCell = scene.selected = null
  scene.trail = []
  id('progress').style.width = '0%'
  id('busy').hidden = false
  id('busy').textContent = '미경험 세포와 FRC 연결을 계산하고 있습니다'
  id('name').textContent = arms[arm][0] + ' · 시드 ' + opt.seed
  id('time').textContent = '00:00'
  id('tick').hidden = opt.pulse === 0
  id('tick').style.left = opt.stim / 6 + '%'
  id('pre').textContent = opt.stim / 60 + '시간까지'
  worker.onerror = (e) => fail(e.message)
  worker.onmessage = ({ data: r }) => {
    if (r.type === 'fail') {
      fail(r.error)
      return
    }
    if (r.type === 'detail') {
      if (r.cell.uid === selected) {
        historyCell = r.cell
        inspect()
      }
      return
    }
    if (r.type === 'export') {
      saveCSV('LN-' + r.key + '-' + r.time, r.body)
      return
    }
    waiting = false
    if (r.geometry) {
      G = scene.geometry = r.geometry
      explain()
      id('busy').hidden = true
    }
    F = scene.frame = r
    if (r.cell && r.cell.uid === selected) historyCell = r.cell
    if (selected != null && r.points[4 * selected] >= 0) scene.trail.push(r.points[4 * selected])
    update()
    scene.draw()
    if (playing && F.time < target) timer = setTimeout(advance, 10)
    else if (playing) play(false)
  }
  worker.postMessage({ action: 'init', cfg: opt })
  explain()
}
on('restart', () => start())
on('rewind', () => start(true))
on('pre', () => play(true, G?.cfg.stim ?? 240))
on('finish', () => play(true))
on('play', () => play(!playing))
on('step', () => {
  play(false)
  if (!waiting && F && F.time < 600) {
    waiting = true
    worker.postMessage({ action: 'step', n: 1, id: selected })
  }
})
on('plus', () => scene.magnify(1.25))
on('minus', () => scene.magnify(0.8))
on('reset', () => {
  scene.reset()
  id('cut').value = 100
  id('cut').oninput()
})
id('cut').oninput = () => {
  scene.cut = +id('cut').value
  id('cutLabel').textContent = scene.cut === 100 ? '전체' : scene.cut + '%'
  scene.draw()
}
for (const [k, v] of Object.entries({
  showNet: 'net',
  showPath: 'showPath',
  showRegion: 'region',
  showFlow: 'flow',
}))
  id(k).onchange = () => {
    scene[v] = id(k).checked
    scene.draw()
  }
function mode(i) {
  scene.mode = i
  document
    .querySelectorAll('[data-mode]')
    .forEach((b) => b.classList.toggle('on', i === +b.dataset.mode))
  id('legend').innerHTML = [
    labels.map((k, j) => dot(colors[j], k)).join(''),
    dot('#64e3d6', 'TRC hi') +
      dot('#8dbdec', 'TRC lo') +
      dot('#ffbf76', 'MRC') +
      dot('#dca1ff', 'FDC 유사'),
    'CXCL13 상대값　' + dot('#4d85cd', '낮음') + dot('#ff6652', '높음'),
    '가상 항원　' + dot('#4d85cd', '낮음') + dot('#ff6652', '높음'),
    [1, 2, 3, 4, 5, 6].map((j) => dot(fateColors[j], fateLabels[j])).join(''),
  ][i]
  scene.draw()
}
document.querySelectorAll('[data-mode]').forEach((b) => (b.onclick = () => mode(+b.dataset.mode)))
function select(k) {
  selected = scene.selected = k < 0 ? null : k
  scene.trail = []
  historyCell = null
  if (selected != null) {
    worker.postMessage({ action: 'detail', id: k })
    if (F?.points[4 * k] >= 0) scene.trail.push(F.points[4 * k])
  }
  scene.draw()
  inspect()
}
on('clear', () => select(-1))
function inspect() {
  const c = historyCell
  if (!c) {
    id('cell').innerHTML =
      '<div class="note">세포를 누르면 활성화 신호와 분화 상태를 봅니다. 드래그로 회전하고 휠로 확대합니다.</div>'
    return
  }
  const p = G.sites[c.site]
  id('cell').innerHTML =
    dot(colors[c.type], labels[c.type] + ' #' + c.uid + '　' + fateLabels[c.state]) +
    (c.left
      ? '<p>' + clock(c.left) + '에 조직에서 유출됐습니다.</p>'
      : row(
          '위치 · µm',
          p
            .slice(0, 3)
            .map((k) => Math.round(k))
            .join(', '),
        ) +
        (c.type < 2
          ? row('활성 지수', fmt(c.activation, 3)) +
            row('BCL6 / PRDM1', fmt(c.BCL6, 2) + ' / ' + fmt(c.PRDM1, 2)) +
            row('처음 활성화', c.firstActive < 0 ? '—' : clock(c.firstActive)) +
            row('결합 누적 시간', c.contact + '분')
          : c.type === 3
            ? row('LT / FDC', fmt(c.LT, 2) + ' / ' + fmt(c.FDC, 2))
            : row('항원 제시', fmt(c.pMHC, 3)))) +
    '<button id="moreCell" class="full">신호 상세 보기 ↗</button>'
  on('moreCell', () => {
    open('세포 신호 · ' + labels[c.type] + ' #' + c.uid)
    const fields =
      c.type === 3
        ? ['LT', 'FDC', 'MRC', 'CXCL13', 'CCL', 'BAFF', 'IL7']
        : c.type === 2
          ? ['antigen', 'pMHC']
          : [
              'activation',
              'signal',
              'receptor',
              'CCR7',
              'CXCR5',
              'support',
              ...(c.type ? ['pMHC', 'antigen', 'CD40', 'IL21', 'help'] : ['TCR', 'CD28', 'ICOS']),
              'BCL6',
              'PRDM1',
              'IRF4',
            ]
    id('content').innerHTML =
      '<p>' +
      fateLabels[c.state] +
      ' · ' +
      clock(F.time) +
      ' · ' +
      (c.firstBranch < 0 ? '분화 기준 미도달' : '첫 분화 기준 도달 ' + clock(c.firstBranch)) +
      '</p>' +
      table(
        ['변수', '상대 지수'],
        fields.map((k) => [k, fmt(c[k], 5)]),
      ) +
      '<p class="sub">receptor는 가상의 인식 좌표입니다. 활성과 유전자 지수는 조절식에 따른 값이며 실측 발현량은 아닙니다. 상세 기록에는 유입 시점부터 현재까지의 결합 시간이 포함됩니다.</p>' +
      (c.partner >= 0 ? '<button id="partner">결합 상대 #' + c.partner + ' 선택</button>' : '')
    if (c.partner >= 0)
      on('partner', () => {
        id('dialog').close()
        select(c.partner)
      })
  })
}
function plot(series, colors, small = false) {
  const W = small ? 250 : 680,
    H = small ? 77 : 183,
    pad = small ? 24 : 40
  const top = Math.max(1, Math.ceil(Math.max(0, ...series.flat().map((a) => a[1]))))
  const pos = (t) => pad + ((W - pad - 13) * t) / 600
  const y = (v) => H - 20 - ((H - 30) * v) / top
  const line = series
    .map(
      (s, i) =>
        '<polyline fill="none" stroke="' +
        colors[i] +
        '" stroke-width="2.2" stroke-linejoin="round" points="' +
        s.map(([t, v]) => pos(t) + ',' + y(v)).join(' ') +
        '"/>',
    )
    .join('')
  const grid = [0, 0.5, 1]
    .map(
      (t) =>
        '<path d="M' +
        pad +
        ' ' +
        y(t * top) +
        'H' +
        (W - 13) +
        '" stroke="#2a3e54"/><text x="' +
        (pad - 6) +
        '" y="' +
        (y(t * top) + 3) +
        '" text-anchor="end">' +
        fmt(top * t, (t * top) % 1 ? 1 : 0) +
        '</text>',
    )
    .join('')
  return (
    '<svg style="width:100%;display:block" viewBox="0 0 ' +
    W +
    ' ' +
    H +
    '" fill="#91a6c2" font-family="Plex" font-size="' +
    (small ? 9 : 12) +
    '">' +
    grid +
    line +
    [0, 120, 240, 360, 480, 600]
      .map(
        (t) =>
          '<text x="' + pos(t) + '" y="' + (H - 5) + '" text-anchor="middle">' + t / 60 + 'h</text>',
      )
      .join('') +
    '</svg>'
  )
}
function update() {
  const last = F.history.at(-1),
    t = F.time,
    g = G.summary,
    cfg = G.cfg
  id('play').disabled = id('step').disabled = id('finish').disabled = t >= 600
  id('pre').disabled = t >= cfg.stim
  id('phase').textContent =
    (cfg.pulse
      ? t < cfg.stim
        ? '항원 자극 전'
        : t < cfg.stim + cfg.duration
          ? '항원 유입 중'
          : '항원 유입 종료'
      : '항원 자극 없음') +
    '　·　' +
    (cfg.normal ? 'Day 0' : 'Xenium')
  id('time').textContent = clock(t)
  id('progress').style.width = t / 6 + '%'
  id('stats').innerHTML =
    row('세포 수', int(g.cellCount)) +
    row('밀도 · 백만/mm³', fmt(g.density / 1e6, 2)) +
    row('FRC 수 / 평균 연결', g.nF + ' / ' + fmt(g.degree)) +
    row('FRC 최근접 거리', fmt(g.frcNN) + ' µm') +
    row('유입 / 유출', int(last.entered) + ' / ' + int(last.left))
  id('scan').textContent = clock(last.minute) + ' 기준'
  id('persist').textContent = last.persistent
  id('excess').textContent = fmt(last.Bexcess) + '%p'
  id('curve').innerHTML = plot([F.history.map((r) => [r.minute, r.persistent])], ['#69eccf'], true)
  id('formation').textContent =
    last.candidate +
    '개 후보 중 ' +
    last.persistent +
    '개가 30분 이상 유지됐습니다. FDC 유사 세포를 포함한 지속 후보는 ' +
    last.withFDC +
    '개입니다.'
  id('response').innerHTML =
    row('항원 보유 DC', last.loadedDC) +
    row('활성 T / B', last.activeT + ' / ' + last.activeB) +
    row('T–B 결합 · 현재 / 누적', last.paired + ' / ' + last.bonds) +
    row('Tfh / 효과기 T 유사', last.tfh + ' / ' + last.effT) +
    row('GC B / 형질세포 유사', last.gcB + ' / ' + last.plasma)
  inspect()
}
function open(title) {
  play(false)
  id('title').textContent = title
  id('content').innerHTML = ''
  if (!id('dialog').open) id('dialog').showModal()
  id('dialog').scrollTop = 0
}
on('close', () => id('dialog').close())
on('live', () => id('dialog').close())
on('responders', () => {
  open('현재 반응 중인 림프구')
  const rows = []
  if (F)
    for (let k = 0; k < F.points.length; k += 4) {
      const [p, t, state, partner] = F.points.subarray(k, k + 4)
      if (t < 0 || t > 1 || (state === 0 && partner < 0)) continue
      rows.push([k / 4, t, state, partner])
    }
  rows.sort((a, b) => b[2] - a[2])
  id('content').innerHTML = rows.length
    ? '<p>현재 활성·분화 기준을 충족했거나 결합 중인 ' +
      rows.length +
      '개 세포입니다. 번호를 누르면 3D 화면에 표시합니다.</p>' +
      table(
        ['세포', '상태', '결합 상대'],
        rows.map(([u, t, k, p]) => [
          '<button class="link" data-focus="' + u + '">' + labels[t] + ' #' + u + '</button>',
          fateLabels[k],
          p < 0 ? '—' : p,
        ]),
      )
    : '<p>활성 또는 결합 중인 림프구가 없습니다. 항원 유입 조건을 선택하고 자극 시점 이후까지 실행하면 반응을 확인할 수 있습니다.</p>'
  document.querySelectorAll('[data-focus]').forEach(
    (b) =>
      (b.onclick = () => {
        id('dialog').close()
        mode(4)
        id('cut').value = 100
        id('cut').oninput()
        select(+b.dataset.focus)
      }),
  )
})
on('assay', () => {
  open('소포 후보 관찰 기록')
  const h = F?.history ?? []
  id('content').innerHTML =
    '<p>10분 간격으로 관측합니다. B세포 밀도, 입체 형태 및 주변부와의 대비를 만족한 영역이 연속 4회 이어지면 지속 후보가 됩니다. 흐린 점선은 순간 후보이고 실선은 지속 후보입니다.</p>' +
    table(
      ['시간', '후보', '지속', '지속 중 FDC 포함', 'B 이웃 초과', '최대 국소 B 비율'],
      h.map((r) => [
        clock(r.minute),
        r.candidate,
        r.persistent,
        r.withFDC,
        fmt(r.Bexcess) + '%p',
        fmt(r.maxB * 100) + '%',
      ]),
    )
})
on('export', () => {
  open('현재 실행과 비교 자료 내보내기')
  id('content').innerHTML =
    '<h4>현재 시뮬레이션</h4><div class="flex">' +
    Object.entries({
      cells: '세포·신호',
      network: 'FRC 연결',
      history: '시간별 관찰',
      centers: '소포 후보',
      pairs: 'T–B 결합',
    })
      .map(([k, v]) => '<button data-save="' + k + '">' + v + ' CSV</button>')
      .join('') +
    '<button id="png">3D 화면 PNG</button><button id="json">재현 설정 JSON</button></div><p id="notice"></p><h4>대조 실험</h4><button id="endCSV">168회 결과 CSV</button> <button id="holdCSV">추가 시드 비교 CSV</button><p class="sub">좌표 단위는 µm, 시간 단위는 분입니다. 위치와 신호는 현재 시점이고 이웃 통계와 소포 검출은 최근 10분 단위의 관찰입니다.</p>'
  document
    .querySelectorAll('[data-save]')
    .forEach((b) => (b.onclick = () => worker.postMessage({ action: 'export', key: b.dataset.save })))
  on('json', () => {
    if (F) save('LN-run.json', JSON.stringify({ version: 5, arm, config: G.cfg, time: F.time }, null, 2))
  })
  on('png', () => {
    const a = document.createElement('a')
    a.href = id('view').toDataURL()
    a.download = 'LN-view.png'
    a.click()
  })
  on('holdCSV', () => save('confirmation.csv', confirmation))
  on('endCSV', () => save('end.csv', endpoints))
})
function studyView(section = 0, prefix = 'm_') {
  open('대조 실험 · 시드 6개씩')
  const el = id('content')
  el.innerHTML =
    '<div class="flex between"><div class="flex tabs">' +
    ['소포 형성', '항원 반응', '구역 합쳐짐']
      .map(
        (t, i) =>
          '<button data-tab="' + i + '" class="' + (i === section ? 'on' : '') + '">' + t + '</button>',
      )
      .join('') +
    '</div><select id="which">' +
    id('source').innerHTML +
    '</select></div><div id="studyBody"></div>'
  id('which').value = prefix
  id('which').onchange = () => studyView(section, id('which').value)
  document
    .querySelectorAll('[data-tab]')
    .forEach((e) => (e.onclick = () => studyView(+e.dataset.tab, prefix)))
  const keys =
    section === 0
      ? ['rest', 'noCX', 'noLT', 'noGuide', 'sparse', 'low', 'high', 'large']
      : ['rest', 'pulse', 'noDC', 'noBCR', 'noPair', 'noCD40', 'rare']
  const v = study.summary[prefix + 'rest']
  const showN = (k) => v[k + 'N'] + '/' + v.n
  const curves = study.curves
  const title =
    section === 0
      ? '지속 소포 후보 수'
      : section === 1
        ? '항원 유입 조건의 활성 세포 수'
        : '가장 큰 B세포 영역의 변화'
  const cols =
    section === 0
      ? ['조건', '4 h 발생', '10 h 발생', '4 h 평균', '10 h 평균', '4 h FDC 포함', '10 h B 이웃 %p']
      : ['조건', '활성 T', '활성 B', '결합 누계', 'Tfh 유사', '효과기 T', 'GC B 유사', '형질세포 유사']
  const tbl = table(
    cols,
    keys
      .filter((k) => study.summary[prefix + k])
      .map((k) => {
        const a = study.summary[prefix + k],
          n = (k) => a[k + 'N'] + '/' + a.n
        return [
          '<button class="link" data-start="' + k + '">' + design[k][0] + ' ↗</button>',
          ...(section === 0
            ? [
                n('early'),
                n('persistent'),
                fmt(a.early, 2),
                fmt(a.persistent, 2),
                n('earlyFDC'),
                fmt(a.Bexcess, 2),
              ]
            : ['activeT', 'activeB', 'bonds', 'tfh', 'effT', 'gcB', 'plasma'].map((m) => fmt(a[m]))),
        ]
      }),
  )
  const graph = (k, m) => curves[prefix + k].map((o) => [o.minute, o[m]])
  const groups =
    section === 0
      ? [graph('rest', 'persistent'), graph('pulse', 'persistent')]
      : [graph('pulse', 'activeT'), graph('pulse', 'activeB')]
  const compare = study.domains.filter((d) => d.arm === prefix + 'rest')
  const sum = (minute) => compare.filter((d) => +d.minute === minute)
  const med = (t, k) => mean(sum(t).map((q) => +q[k]))
  const geometry = table(
    ['시점', 'B가 풍부한 지점', '큰 연결 영역 수', '최대 영역 점유율', '중심부 B 비율'],
    [240, 600].map((t) => [
      clock(t),
      fmt(med(t, 'probes')),
      fmt(med(t, 'components')),
      fmt(100 * med(t, 'dominant_share')) + '%',
      fmt(100 * med(t, 'inside')) + '%',
    ]),
  )
  id('studyBody').innerHTML =
    '<h4>' +
    title +
    '</h4>' +
    (section === 2
      ? '<p>무자극 실행에서 B세포가 70% 이상인 지점들을 연결했습니다. 가장 큰 영역이 차지하는 지점 비율이 높아져도 중심 주위 구 안에 B세포가 충분히 많지 않으면 소포로 판정하지 않습니다.</p>' +
        geometry +
        table(
          ['시드', '시점', '지속 후보', '최대 영역 점유율', '중심부 B 비율', '입체 형태 지수'],
          compare.map((q) => [
            q.seed,
            clock(+q.minute),
            q.persistent,
            fmt(100 * q.dominant_share) + '%',
            fmt(100 * q.inside) + '%',
            fmt(q.compactness, 2),
          ]),
        ) +
        '<p class="note">연결 영역 수는 14개 이상의 평가 지점을 포함한 영역만 셉니다. 이 분석은 두 시점의 집단 형태를 비교합니다. 개별 소포의 합체 계보를 추적하지 않았습니다.</p>'
      : '<div class="flex">' +
        dot(colors[0], section ? '활성 T' : '무자극') +
        dot(colors[1], section ? '활성 B' : '4시간에 항원 유입') +
        '</div>' +
        plot(groups, colors) +
        (section
          ? '<p>4시간까지 두 조건의 배치는 같습니다. 활성화와 분화 지수는 각 세포가 받은 입력에 따라 바뀝니다. 표는 10시간 시점의 평균이고 결합은 누적 사건 수입니다.</p>'
          : '<p>무자극에서 30분 이상 지속된 후보가 나온 실행은 4시간에 ' +
            showN('early') +
            '회, 10시간에 ' +
            showN('persistent') +
            '회입니다. 평균은 실행당 후보의 수입니다. FDC 포함 열은 후보 안에 FDC 유사 세포도 있었던 실행의 비율입니다.</p>') +
        tbl +
        '<p class="sub">조건 이름을 누르면 시드 42로 현재 실행을 초기화합니다. 같은 시드의 대조가 반복되므로 168개 독립 표본으로 볼 수 없습니다. 표의 효과기·분화 분류는 모형의 반응 지수입니다. 좁은 인식 범위에서는 가상 항원과 수용체가 맞는 범위를 100분의 1로 줄였습니다.</p>')
  if (section === 0 && prefix === 'm_') {
    const [header, ...lines] = confirmation.trim().split(/\r?\n/)
    const ks = header.split(',')
    const rows = lines.map((s) => Object.fromEntries(s.split(',').map((v, i) => [ks[i], v])))
    const data = []
    for (const group of ['exploration', 'followup'])
      for (const key of ['m_rest', 'm_high']) {
        const sub = rows.filter((o) => o.cohort === group && o.arm === key)
        data.push([
          (group === 'exploration' ? '주 분석' : '새 시드') +
            ' · ' +
            (key === 'm_rest' ? '기본' : '높은 밀도'),
          ...['early', 'persistent', 'strict', 'withFDC'].map(
            (k) => sub.filter((q) => +q[k] > 0).length + '/6',
          ),
        ])
      }
    id('studyBody').innerHTML +=
      '<h4>밀도를 바꾼 뒤 새 시드에서 재확인</h4><p>주 분석을 확인한 뒤 무자극 기본·높은 밀도를 시드 201–206으로 12회 더 계산했습니다. 표는 각 기준을 만족한 실행 수입니다. 오른쪽 두 열은 10시간 기준입니다.</p>' +
      table(['집단', '4 h 발생', '10 h 발생', '엄격 판정', 'FDC 포함'], data) +
      '<p class="sub">고밀도에서 나타난 10시간 유지율 증가는 새 시드에서 재현되지 않았습니다. 시드 선택 메뉴에서 추가 초기 배치를 재현할 수 있습니다. 초기 배치만 바꾼 계산으로 실제 정상 조직의 밀도 효과를 확정할 수 없습니다.</p>'
  }
  document.querySelectorAll('[data-start]').forEach(
    (b) =>
      (b.onclick = () => {
        id('source').value = prefix
        id('seed').value = 42
        id('arm').value = b.dataset.start
        id('timing').value = 240
        id('dialog').close()
        start()
      }),
  )
}
on('study', () => studyView())
on('compare', () => studyView(0, id('source').value))
on('method', () => {
  open('측정 근거와 모형의 한계')
  const f = study.geometry
  id('content').innerHTML =
    '<div class="note">조직의 형태와 그물망을 가정하고 각 세포의 종류와 위치를 따로 정합니다. B·T 구역이나 소포 중심을 지정하지 않습니다. 유입 세포까지 모두 미경험 림프구로 시작합니다. 분자 반응 규칙, 시간 상수, 인식 범위는 가설입니다.</div>' +
    '<h4>실측 자료에서 모형으로</h4><p>Horsnell 등(2022)의 자극 전 DAPI 그림 1개에서 국소 밝기 최댓값을 세어 밀도를 추정했습니다. 분석 설정 9개의 중앙값은 ' +
    int(Math.round(median(packing.rows.map((r) => r.areaDensity)))) +
    '개/mm²입니다. 핵이 관찰되는 유효 깊이를 8 µm로 가정하고 6·10 µm로도 계산했습니다. 별도로 분석한 Xenium 11개 시야의 중앙값은 ' +
    int(Math.round(reference.density)) +
    '개/mm²이며 자극 후 표본입니다.</p>' +
    table(
      ['정상 영상 기준', '기본값 또는 실행 평균'],
      [
        ['FRC 최근접 거리', fmt(mean(f.map((o) => o.frcNN)), 2) + ' µm'],
        ['FRC 연결 수 중앙값 · 시드 평균', fmt(mean(f.map((o) => o.medDegree)))],
        ['국소 군집계수', fmt(mean(f.map((o) => o.clustering)), 3)],
        ['통로 그래프 평균 연결 수', fmt(reference.conduitDegree, 3)],
        [
          '모형 내 빈 공간 지름 · 부피 가중',
          fmt(mean(study.mesh.filter((o) => o.arm === 'm_rest').map((o) => +o.volume_weighted_um))) +
            ' µm',
        ],
      ],
    ) +
    '<p>마우스 FRC 연결 수와 간격을 참고해 그물망을 생성했습니다. 통로의 연결 수는 공개 행렬에서 가져왔습니다. 실측 그래프의 좌표와 특정 마우스의 림프절 전체를 복원한 것은 아닙니다. 빈 공간 지름은 Assen 등의 정상 대조 그림에서 읽은 약 16 µm보다 큽니다. 두 계산의 해상도와 구 채우기 방식도 다릅니다.</p>' +
    '<details><summary>소포의 공간 판정</summary><p>12 µm마다 반경 32 µm에 B가 50개 이상이고 B·T 중 70% 이상인 지점을 찾습니다. 14개 이상 연결되고 입체 형태, 내부 B 비율 70%, 바깥층 대비 12%p 차이를 충족한 후보를 10분마다 연결합니다. 4회 연속이면 30분 지속입니다. FDC는 사후에 확인합니다.</p></details>' +
    '<details><summary>항원 감지와 분화</summary><p>항원은 연결된 통로를 따라 퍼집니다. B세포는 BCR에 따라 항원을 포획하고 T세포는 DC에 제시된 항원과 보조 자극을 통합합니다. 이어지는 T–B 접촉에서 ICOS, CD40 및 IL-21이 변합니다. BCL6·PRDM1 상호 억제와 IRF4 반응이 분화 유사 상태를 바꿉니다. 세포별 운명과 활성 비율은 미리 정하지 않습니다. T세포는 도움 T로 반응할 수 있는 CD4 계열만 단순화했습니다.</p></details>' +
    '<details><summary>단위와 생물학적 범위</summary><p>한 단계는 모형 1분입니다. 이동은 고밀도 격자의 확률적 자리 교환으로 계산합니다. 입력 유속은 기존 Stokes–Brinkman 기준장을 축소해 사용합니다. 전체 기관 성장, 세포 증식, 실제 시간 보정과 항체 생산은 포함하지 않습니다. 표지 반응은 실측 전사체 또는 계통 추적 결과와 구별해야 합니다.</p></details>' +
    '<h4>원문과 자료</h4>' +
    [
      ['Horsnell 등 · 정상 마우스 세포 밀도', 'https://doi.org/10.1038/s41590-022-01272-5'],
      ['Assen 등 · 세망 간격과 조직 역학', 'https://doi.org/10.1038/s41590-022-01257-4'],
      ['Novkovic 등 · FRC 연결', 'https://doi.org/10.1371/journal.pbio.1002515'],
      ['Rodda 등 · 마우스 기질 아틀라스', 'https://doi.org/10.1016/j.immuni.2018.04.006'],
      ['공개 림프절 통로 연결 행렬', reference.conduits],
      ['마우스 Xenium 공간 자료', 'https://doi.org/10.5281/zenodo.15871881'],
      ['Okada 등 · 항원 경험 B와 도움 T의 결합', 'https://doi.org/10.1371/journal.pbio.0030150'],
      ['Johnston 등 · BCL6와 Blimp-1', 'https://doi.org/10.1126/science.1175870'],
      ['Ochiai 등 · IRF4 조절', 'https://pubmed.ncbi.nlm.nih.gov/23684984/'],
    ]
      .map(
        ([n, url]) =>
          '<div><a href="' + url + '" target="_blank" rel="noreferrer">' + n + ' ↗</a></div>',
      )
      .join('')
})
mode(0)
start()
