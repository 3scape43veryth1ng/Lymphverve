import { draw } from './scene.js'
import { conditions } from './model.js'
import study from './results/study.json' with { type: 'json' }
import pbs from './pbs.csv'
import genes from './genes.csv'
import gaps from './results/intermediate_spots.csv'
const $ = (id) => document.getElementById(id),
  $$ = (s) => [...document.querySelectorAll(s)]
const state = { mode: 0, rule: 1, labels: true, net: false }
const reset = () => Object.assign(state, { yaw: -0.35, pitch: 0.28, zoom: 1, clip: 1.1 })
reset()
let data = [],
  demo,
  at = 60,
  timer,
  workers = [],
  running = false
const name = (a) => conditions[a][0]
const saved = ['v5', 'strong']
const opts = [
  'strong',
  'local',
  'freeze',
  'off',
  'blind',
  'short',
  'long',
  'light',
  'plain',
  'noLT',
  'noCX',
  'noCC',
  'trc',
  'retain',
  'larger',
]
$('arm').innerHTML = opts.map((a) => '<option value="' + a + '">' + name(a) + '</option>').join('')
$('stage').innerHTML = [0, 1]
  .map(
    (j) =>
      '<article><div class="title"><h2><em></em><span id="t' +
      j +
      '"></span></h2><span class="state" id="s' +
      j +
      '"></span></div><canvas class="view" id="v' +
      j +
      '" aria-label="림프절 3D 보기 ' +
      (j + 1) +
      '"></canvas><div class="metrics" id="m' +
      j +
      '"></div></article>',
  )
  .join('')
const available = () => (data.length === 2 ? Math.min(...data.map((d) => d.frames.length - 1)) : -1)
const clock = (t) => [Math.floor(t / 60), t % 60].map((v) => ('0' + v).slice(-2)).join(':')
const pct = (x) => (100 * x).toFixed(1) + '%'
function legend() {
  $('legend').textContent = [
    '색과 번호는 연결 영역별로 표시합니다. 14개 지점 미만의 영역은 표면에서 제외합니다.',
    '보라색 B세포　·　민트색 T세포　·　10분 단위 위치',
    '주황색 FDC 유사　·　보라색 CXCL13 우세　·　청색 CCL 우세',
    '색을 띤 선은 18 µm 이내의 연결입니다. 크기가 작은 양성 군집은 회색입니다.',
  ][state.mode]
}
// The slice viewer subscribes to the same pair and clock. The standalone v6 build uses no subscriber.
let observer
export function subscribe(fn) {
  observer = fn
  render()
}
export function paired(options) {
  if (running) throw Error('현재 계산이 진행 중입니다.')
  $('seed').value = options.seed
  $('arm').value = options.arm
  $('duration').value = options.end
  compute(options)
}
export const navigate = (jumpTo) => jump(jumpTo)
const notify = () => observer?.({ data, at, available: available(), running, playing: !!timer })
function render() {
  if (available() < 0) {
    notify()
    return
  }
  at = Math.max(0, Math.min(available(), at))
  $('clock').textContent = clock(at * 10)
  $('time').max = available()
  $('time').value = at
  $$('[data-time]').forEach((b) => (b.disabled = +b.dataset.time > available()))
  for (const [j, d] of data.entries()) {
    const f = d.frames[at],
      m = f.stats[state.rule],
      s = $('s' + j)
    $('t' + j).textContent = d.displayName || name(d.arm)
    s.textContent = m.stable
      ? '2시간 유지'
      : m.giant
        ? '거대 영역'
        : m.pairs
          ? '후보 쌍 관찰'
          : '지속 쌍 없음'
    s.className = 'state ' + (m.stable ? 'pass' : m.giant ? 'alert' : '')
    $('m' + j).innerHTML = [
      ['연결 영역', m.count],
      ['최대 비중', m.count ? pct(m.share) : '–'],
      ['형태 후보', m.candidate],
      ['쌍 유지', m.minutes + '분'],
    ]
      .map(([k, v]) => '<div>' + k + '<b>' + v + '</b></div>')
      .join('')
    draw($('v' + j), d, at, state)
  }
  if (!running)
    $('status').textContent =
      '시드 ' +
      data[0].seed +
      '　·　' +
      data[0].geometry.summary.cellCount.toLocaleString('en-US') +
      ' cells　·　' +
      data[0].geometry.summary.nF +
      ' FRC'
  legend()
  trend()
  notify()
}
function trend() {
  const el = $('trend'),
    W = el.clientWidth,
    H = el.clientHeight
  if (!W) return
  el.width = W * 2
  el.height = H * 2
  const c = el.getContext('2d')
  c.scale(2, 2)
  c.font = '10px Plex'
  const x = (i) => 36 + (i * (W - 56)) / Math.max(1, available()),
    y = (v) => 9 + (H - 28) * (1 - v)
  for (const v of [1, 0.5, 0]) {
    c.fillStyle = '#8496ae'
    c.fillText(v * 100 + '%', 0, y(v) + 3)
    c.fillStyle = '#233448'
    c.fillRect(36, y(v), W - 56, 1)
  }
  for (let i = 0; i <= available(); i += available() > 60 ? 24 : 12) {
    c.fillStyle = '#8496ae'
    c.fillText(i / 6 + 'h', x(i) - 6, H - 3)
  }
  data.forEach((d, k) => {
    const col = ['#b29fff', '#67dfca'][k]
    c.strokeStyle = col
    c.lineWidth = 1.9
    c.beginPath()
    for (let i = 0; i <= available(); i++) {
      const m = d.frames[i].stats[state.rule]
      if (m.count) c.lineTo(x(i), y(m.share))
      else c.moveTo(x(i), y(0))
    }
    c.stroke()
  })
  c.fillStyle = '#ffffff99'
  c.fillRect(x(at), 3, 1, H - 16)
}
const stop = () => {
  clearInterval(timer)
  timer = null
  $('play').textContent = '▶ 재생'
  observer?.({ data, at, available: available(), running, playing: false, stopped: true })
}
function jump(n) {
  stop()
  at = n
  render()
}
$('play').onclick = () => {
  if (timer) return stop()
  if (at >= available()) jump(0)
  $('play').textContent = 'Ⅱ 멈춤'
  timer = setInterval(() => {
    if (at >= available()) return stop()
    at++
    render()
  }, 175)
  notify()
}
$('time').oninput = (e) => jump(+e.target.value)
$('next').onclick = () => jump(at + 1)
$('prev').onclick = () => jump(at - 1)
$('trend').onclick = (e) =>
  jump(Math.round(((e.offsetX - 36) * available()) / ($('trend').clientWidth - 56)))
$$('[data-time]').forEach((b) => (b.onclick = () => jump(+b.dataset.time)))
for (const key of ['labels', 'net'])
  $(key).onchange = (e) => {
    state[key] = e.target.checked
    render()
  }
$('depth').oninput = (e) => {
  state.clip = e.target.value / 100
  render()
}
$('view').onclick = () => {
  reset()
  $('depth').value = 110
  render()
}
$('cut').onchange = (e) => {
  state.rule = +e.target.value
  render()
}
$$('[data-mode]').forEach(
  (b) =>
    (b.onclick = () => {
      state.mode = +b.dataset.mode
      $$('[data-mode]').forEach((q) => q.classList.toggle('sel', q === b))
      render()
    }),
)
for (const el of $$('.view')) {
  let dragging
  el.onpointerdown = (e) => {
    el.setPointerCapture(e.pointerId)
    dragging = [e.clientX, e.clientY, state.yaw, state.pitch]
  }
  el.onpointermove = (e) => {
    if (dragging) {
      state.yaw = dragging[2] + (e.clientX - dragging[0]) * 0.009
      state.pitch = dragging[3] + (e.clientY - dragging[1]) * 0.009
      render()
      return
    }
    let best = 145,
      hit
    for (const [q, text] of el.hits || []) {
      const ds = (q[0] - e.offsetX) ** 2 + (q[1] - e.offsetY) ** 2
      if (ds < best) {
        best = ds
        hit = text
      }
    }
    if (hit) $('legend').textContent = hit
    else legend()
  }
  el.onpointerup = el.onpointercancel = () => {
    dragging = null
  }
  el.onpointerleave = legend
  el.onwheel = (e) => {
    e.preventDefault()
    state.zoom = Math.max(0.6, Math.min(4, state.zoom * Math.exp(-e.deltaY * 0.001)))
    render()
  }
}
window.addEventListener('resize', render)
function finish() {
  running = false
  for (const w of workers) w.terminate()
  workers = []
  $('run').textContent = observer ? 'v6 새 계산' : '새로 계산'
  for (const k of ['arm', 'seed', 'duration', 'first', 'second']) $(k).disabled = false
  render()
}
function compute(options = null) {
  if (running) {
    finish()
    $('status').textContent = '계산 중단 · ' + Math.max(available(), 0) * 10 + '분까지'
    return
  }
  if (!$('seed').value || !$('seed').reportValidity()) return
  const seed = +$('seed').value,
    arm = $('arm').value,
    end = +$('duration').value
  stop()
  running = true
  $('run').textContent = '중단'
  $('status').textContent = '두 모형 초기화 중'
  for (const k of ['arm', 'seed', 'duration', 'first', 'second']) $(k).disabled = true
  data = [{ frames: [] }, { frames: [] }]
  if (options) {
    data[0].displayName = '기준 · ' + name(arm)
    data[1].displayName = '통합 · ' + name(arm)
    data[1].parameters = options.parameters
    data[1].recipe = options.recipe
  }
  at = 0
  notify()
  for (let j = 0; j < 2; j++) {
    const el = $('v' + j)
    el.width = el.width
    for (const key of ['s', 't', 'm']) $(key + j).textContent = ''
  }
  const url = URL.createObjectURL(new Blob([$('work').textContent], { type: 'text/javascript' }))
  const fail = () => {
    finish()
    $('status').textContent = '계산 오류 · 브라우저의 Worker 설정을 확인하세요.'
  }
  for (const [j, a] of [options ? arm : arm === 'larger' ? 'bigV5' : 'v5', arm].entries()) {
    const w = new Worker(url)
    workers.push(w)
    w.onerror = fail
    w.onmessage = ({ data: m }) => {
      if (m.error) return fail()
      if (m.geometry) Object.assign(data[j], m)
      if (m.frame) data[j].frames.push(m.frame)
      if (m.done) data[j].done = true
      const n = available()
      if ((n >= 0 && n !== at) || n === 0) {
        at = n
        $('status').textContent = '시드 ' + seed + '　·　계산 중 ' + Math.round((1000 * n) / end) + '%'
        render()
      }
      if (data.every((d) => d.done)) finish()
    }
    w.postMessage({ arm: a, seed, end, parameters: data[j].parameters })
  }
  URL.revokeObjectURL(url)
}
$('run').onclick = () => compute()
$('csv').onclick = () => {
  if (available() < 0) return
  const rows = [
    'arm,seed,minute,threshold,count,area,share,giant,candidate,old30,fdc30,tracks120,pairs,minutes,stable,joins,excess',
  ]
  for (const d of data)
    for (const f of d.frames.slice(0, available() + 1))
      f.stats.forEach((m, j) =>
        rows.push(
          [
            d.parameters ? 'integrated_' + d.arm : d.arm,
            d.seed,
            f.time,
            65 + 5 * j,
            ...Object.values(m),
            f.excess,
          ].join(','),
        ),
      )
  const a = document.createElement('a')
  a.href = URL.createObjectURL(new Blob([rows.join('\n')], { type: 'text/csv' }))
  a.download = 'LN-' + data[0].seed + '-' + data[1].arm + '.csv'
  a.click()
  setTimeout(() => URL.revokeObjectURL(a.href), 5000)
}
function table(titles, rows) {
  return (
    '<div class="scroll"><table><thead><tr>' +
    titles.map((q) => '<th>' + q + '</th>').join('') +
    '</tr></thead><tbody>' +
    rows.map((row) => '<tr>' + row.map((x) => '<td>' + x + '</td>').join('') + '</tr>').join('') +
    '</tbody></table></div>'
  )
}
function report() {
  const all = study.stats.filter((v) => v.cut === 70),
    val = all.filter((v) => v.phase === 'validation')
  const summary = (rows) =>
    table(
      [
        '모형',
        '시점',
        '반복',
        '거대 영역',
        '영역 2개 이상',
        '후보 쌍',
        '2시간 유지',
        '최대 비중 평균',
        '양성 지점 평균',
      ],
      rows.map((q) => [
        name(q.arm),
        q.minute / 60 + ' h',
        q.n,
        q.giant,
        q.two,
        q.pairNow,
        q.stable,
        pct(q.meanShare),
        q.meanArea.toFixed(1),
      ]),
    )
  const parts = (t, k) =>
    ['v5', 'strong'].map((a) => val.find((o) => o.arm === a && o.minute === t)[k] + '/12').join(' → ')
  $('studybody').innerHTML =
    '<div class="insights">' +
    [
      ['10시간 · 거대 영역', parts(600, 'giant')],
      ['10시간 · 같은 쌍 2시간 유지', parts(600, 'stable')],
      ['10–20시간 · 같은 쌍 계속 유지', parts(1200, 'through')],
    ]
      .map(
        ([l, v]) => '<div class="panel">' + l + '<b>' + v + '</b><p>기존 모형 → 공간 대비 3</p></div>',
      )
      .join('') +
    '</div><p>공간 대비를 크게 하면 넓게 이어진 영역은 줄어듭니다. 10시간에 분리된 소포 후보 쌍을 2시간 유지한 횟수는 늘지 않았습니다. ‘공간 대비 3’은 이동 신호에서 주변 38 µm 척도의 평균 신호를 세 배 차감하는 가설입니다. 세포가 이런 연산을 한다는 직접 근거는 없습니다.</p>' +
    summary(val.sort((a, b) => a.minute - b.minute)) +
    '<h2>세부 판정</h2><p class="note">B세포 50개 이상이고 B 비율이 70% 이상인 지점이 14개 이상 연결돼야 한 영역입니다. 거대 영역은 양성 지점이 28개 이상이고 한 영역이 80% 이상을 차지한 경우입니다. 후보 쌍은 형상과 경계 대비를 통과하고 각각 FDC 유사 세포가 있는 두 후보의 판정 구가 겹치지 않는 경우입니다. 거대 영역이 있으면 제외합니다. 2시간 유지는 10분 간격으로 13회 같은 쌍이 이어진 경우입니다.</p><h2>검출 기준에 따른 차이</h2>' +
    table(
      ['10시간 기준', '시드 수', '거대 영역', '2시간 유지', '최대 비중 평균'],
      study.stats
        .filter((x) => x.phase === 'validation' && x.minute === 600 && saved.includes(x.arm))
        .map((x) => [name(x.arm) + ' · ' + x.cut + '%', x.n, x.giant, x.stable, pct(x.meanShare)]),
    ) +
    '<h2>모형 가정에 따른 차이</h2><p>새 시드 중 첫 6개에 적용한 탐색 비교입니다. 선형 크기를 늘린 경우는 같은 크기의 기존 모형과 비교합니다.</p>' +
    summary(all.filter((x) => x.phase === 'sensitivity')) +
    '<h2>큰 조직에서 추가 확인</h2><p>크기 효과를 관찰한 뒤 새로 선택한 시드 401–408입니다. 선형 크기 1.2배, 같은 세포 밀도 조건입니다.</p>' +
    summary(all.filter((x) => x.phase === 'extension')) +
    '<h2>4시간부터 개입한 비교</h2><p>초기 배치 42, 43, 44, 101, 102, 103을 사용했습니다. 개입 전에는 기존 모형과 세포 ID와 위치가 같습니다.</p>' +
    summary(all.filter((x) => x.phase === 'mechanism'))
}
const parse = (txt) => {
  const [head, ...rows] = txt.trim().split(/\r?\n/)
  return rows.map((row) => {
    const v = row.split(',')
    return Object.fromEntries(head.split(',').map((h, i) => [h, v[i]]))
  })
}
function vis() {
  const between = new Set(parse(gaps).map((x) => x.id))
  const spots = parse(pbs),
    marks = ['score', 'Cxcl13', 'Ccl19', 'Ccl21a', 'Cxcr5', 'Ccr7']
  $('maps').innerHTML = ''
  for (const gene of marks) {
    const values = spots.map((p) => (gene === 'score' ? +p.score : (1e4 * p[gene]) / p.total))
    const lo = gene === 'score' ? Math.min(...values) : 0,
      hi = Math.max(...values)
    const el = document.createElement('article')
    el.className = 'panel'
    el.innerHTML =
      '<h2>' +
      (gene === 'score' ? 'B·T 상대 점수' : gene) +
      '</h2><canvas width="630" height="454"></canvas><p>' +
      lo.toFixed(2) +
      '　–　' +
      hi.toFixed(2) +
      (gene === 'score' ? '　·　주황색은 B 표지 우세 방향' : '　/　총 카운트 1만 개') +
      '</p>'
    $('maps').append(el)
    const c = el.querySelector('canvas').getContext('2d')
    const x = Math.min(...spots.map((p) => +p.x)),
      y = Math.min(...spots.map((p) => +p.y))
    spots.forEach((p, i) => {
      const v = Math.sqrt((values[i] - lo) / (hi - lo))
      c.fillStyle =
        gene === 'score'
          ? 'rgb(' + [50 + 197 * v * v, 130 + 40 * v, 215 - 125 * v * v].join(',') + ')'
          : 'rgb(' + [32 + 125 * v * v, 57 + 191 * v, 87 + 115 * v].join(',') + ')'
      c.beginPath()
      c.arc(20 + (p.x - x) * 0.145, 20 + (p.y - y) * 0.145, 10.7, 0, Math.PI * 2)
      c.fill()
      if (between.has(p.id)) {
        c.strokeStyle = 'white'
        c.lineWidth = 2.5
        c.stroke()
      }
    })
  }
  $('gene').innerHTML = table(
    ['유전자', 'B 표지 상위 93곳', '바깥 이웃 90곳', '나머지 186곳', '상관계수 ρ'],
    parse(genes)
      .filter((g) => marks.includes(g['']))
      .map((g) => [g[''], ...[g.high, g.rim, g.other, g.rho].map((v) => (+v).toFixed(3))]),
  )
}
$$('[data-tab]').forEach(
  (b) =>
    (b.onclick = () => {
      stop()
      for (const q of $$('[data-tab]')) {
        const on = q === b
        q.classList.toggle('sel', on)
        $(q.dataset.tab).hidden = !on
      }
      render()
    }),
)
const loadArchive = async (id) => {
  const bytes = Uint8Array.from(atob($(id).textContent), (v) => v.charCodeAt(0))
  return new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).json()
}
let large
async function example(isLarge) {
  if (running) return
  stop()
  $('seed').value = isLarge ? 402 : 301
  $('arm').value = isLarge ? 'larger' : 'strong'
  $('duration').value = 1200
  $('cut').value = 1
  state.rule = 1
  $('view').click()
  $('net').checked = state.net = false
  $('labels').checked = state.labels = true
  document.querySelector('[data-mode="0"]').click()
  for (const k of ['first', 'second', 'run']) $(k).disabled = true
  try {
    if (isLarge) large ??= await loadArchive('large')
    else demo ??= await loadArchive('demo')
    data = isLarge ? large : demo
    jump(isLarge ? 120 : 60)
  } catch (e) {
    compute()
  } finally {
    for (const k of ['first', 'second', 'run']) $(k).disabled = false
  }
}
$('first').onclick = () => example(false)
$('second').onclick = () => example(true)
report()
vis()
example(false)
