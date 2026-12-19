import {
  Box,
  ChartNoAxesCombined,
  Database,
  CircleHelp,
  Download,
  Layers,
  SlidersHorizontal,
  RotateCcw,
  Settings2,
  ChevronRight,
  ChartPie,
  ScatterChart,
  Waves,
  Activity,
  Dna,
  Scan,
  Plus,
  Minus,
  Maximize2,
  Minimize2,
  Mouse,
  ScanSearch,
  Pause,
  Play,
  StepForward,
  ChevronDown,
  ChevronLeft,
  Search,
  LocateFixed,
  Info,
  Network,
  X,
  Eye,
  EyeOff,
  Upload,
  FileText,
  Image,
  ArrowUpRight,
  Check,
  RefreshCw,
} from 'lucide'
import { Simulation, Tracers, types, colors, defaults, codes, genes, signalNames, grid } from './live.js'
import { View, avatar } from './render.js'
import { DT, clamp, zones, H } from '../mouse/flow.js'
import { parameters, readInput, snapshot, asCSV, formatTime } from './io.js'
import { af, molecule } from '../mouse/protein.js'
import tissue from '../data/section.png'
import atlas from '../data/atlas.json' with { type: 'json' }
import evidence from '../mouse/evidence.json' with { type: 'json' }
import { library, panels } from '../mouse/evidence.js'
import { measure } from '../mouse/stats.js'
const icons = {
  Box,
  ChartNoAxesCombined,
  Database,
  CircleHelp,
  Download,
  Layers,
  SlidersHorizontal,
  RotateCcw,
  Settings2,
  ChevronRight,
  ChartPie,
  ScatterChart,
  Waves,
  Activity,
  Dna,
  Scan,
  Plus,
  Minus,
  Maximize2,
  Minimize2,
  Mouse,
  ScanSearch,
  Pause,
  Play,
  StepForward,
  ChevronDown,
  ChevronLeft,
  Search,
  LocateFixed,
  Info,
  Network,
  X,
  Eye,
  EyeOff,
  Upload,
  FileText,
  Image,
  ArrowUpRight,
  Check,
  RefreshCw,
}
const $ = (s) => document.querySelector(s),
  $$ = (s) => [...document.querySelectorAll(s)],
  id = (s) => document.getElementById(s)
function icon(k, n = 17) {
  return `<svg width="${n}" height="${n}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">${icons[
    k
  ]
    .map(
      ([tag, attr]) =>
        '<' +
        tag +
        ' ' +
        Object.entries(attr)
          .map(([key, v]) => key + '="' + v + '"')
          .join(' ') +
        '/>',
    )
    .join('')}</svg>`
}
$$('i[i]').forEach((x) => {
  const key = x.getAttribute('i')
  if (x.parentNode.title) x.parentNode.setAttribute('aria-label', x.parentNode.title)
  x.outerHTML = icon(key, key === 'Pause' ? 19 : 17)
})
const sigColors = ['#51e8cd', '#ae92ff', '#f7bc64', '#72aaff', '#fb88ab'],
  guide = ['피막·혈관', '구조 이름', 'FRC 그물망', '선택 세포 궤적'],
  fields = [
    '림프 유속',
    'CCL21',
    'CXCL13',
    'IL-6',
    'CCL19',
    'IL-7',
    'BAFF',
    'EBI2 리간드',
    '림프관 잠재 용량',
  ]
const view = new View(id('volume')),
  dlg = id('dialog'),
  body = id('body')
let sim,
  running = true,
  dirty = true,
  infoDirty = true,
  cleanup,
  custom = null,
  share = null,
  events = [],
  timer,
  speed = 10,
  acc = 0,
  mouse = null,
  prev = 0,
  perf = 0,
  pausedBefore = true
const active = () => sim.cells[view.selected]
const notify = (msg) => {
  const el = id('toast')
  el.textContent = msg
  el.hidden = false
  clearTimeout(timer)
  timer = setTimeout(() => (el.hidden = true), 2200)
}
const num = (n) => Number(n).toLocaleString('en-US')
const code = (c) => codes[c.t] + '-' + String(c.uid + 1).padStart(4, '0')
function status(run) {
  running = run
  acc = 0
  document.body.classList.toggle('paused', !run)
  id('play').innerHTML = icon(run ? 'Pause' : 'Play', 19)
  id('state').textContent = run ? '실행 중' : '일시 정지'
}
function toggle(on, label, i) {
  return `<button class="row ${on ? 'on' : ''}" aria-pressed="${on}" data-i="${i}">${label}<span class="switch"></span></button>`
}
function layers() {
  id('layers').innerHTML = guide.map((s, i) => toggle(view.show[i], s, i)).join('')
  $$('#layers button').forEach(
    (b, i) =>
      (b.onclick = () => {
        view.show[i] = !view.show[i]
        layers()
        dirty = true
      }),
  )
}
function legend() {
  const counts = types.map(() => 0)
  sim.cells.forEach((c) => counts[c.t]++)
  id('count').textContent = num(sim.cells.length)
  id('legend').innerHTML = types
    .map(
      (name, t) =>
        `<button class="row ${view.visible[t] ? '' : 'off'}" aria-pressed="${view.visible[t]}" title="${name} 표시 전환"><b style="background:${colors[t]};--halo:${colors[t]}60"></b>${name}<span class="mono">${num(counts[t])}</span>${icon(view.visible[t] ? 'Eye' : 'EyeOff', 15)}</button>`,
    )
    .join('')
  $$('#legend button').forEach(
    (b, i) =>
      (b.onclick = () => {
        view.visible[i] = !view.visible[i]
        if (!view.visible[active().t]) {
          const c = sim.cells.find((c) => view.visible[c.t])
          if (c) select(c.id)
        }
        legend()
        dirty = true
      }),
  )
}
function slider(k, el, val, fn, p = parameters[k]) {
  const [name, lo, hi, inc, unit] = p
  el.insertAdjacentHTML(
    'beforeend',
    `<label class="param"><div class="row"><span>${name}</span><div><output id="v_${k}"></output><small>${unit}</small></div></div><input aria-label="${name}" type="range" min="${lo}" max="${hi}" step="${inc}" value="${val}" id="r_${k}"></label>`,
  )
  const r = id('r_' + k)
  const update = () => {
    r.style.setProperty('--fill', ((r.value - lo) / (hi - lo)) * 100 + '%')
    id('v_' + k).value = (+r.value).toFixed(inc < 0.1 ? 2 : inc < 1 ? 1 : 0)
  }
  r.oninput = () => {
    update()
    if (k !== 'k') fn(+r.value)
  }
  r.onchange = () => {
    if (k === 'k') fn(+r.value)
  }
  update()
}
function setParam(k, v) {
  if (sim.cfg[k] === v) return
  sim.set(k, v)
  events.push([sim.time, k, v])
  dirty = infoDirty = true
  if (id('hyd')) id('hyd').textContent = hydText()
}
const keys = Object.keys(parameters)
function sliders() {
  id('sliders').innerHTML = ''
  keys.slice(0, 5).forEach((k) => slider(k, id('sliders'), sim.cfg[k], (v) => setParam(k, v)))
}
function select(i) {
  view.selected = i
  view.track = []
  view.history = []
  view.trail = []
  const c = active()
  if (!view.visible[c.t]) {
    view.visible[c.t] = true
    legend()
  }
  avatar(id('avatar'), c.t)
  id('cellTitle').textContent = types[c.t]
  id('cellTitle').style.color = colors[c.t]
  id('id').textContent = 'ID ' + code(c)
  record()
  dirty = infoDirty = true
}
function init(cfg = defaults, input = null) {
  custom = input
  sim = new Simulation(cfg, input)
  view.computed = -1
  view.archived = null
  view.tracers = new Tracers(sim)
  events = []
  share = { ...sim.cfg }
  view.visible = types.map(() => true)
  view.cut = 100
  view.reset()
  select(
    sim.cells.find((c) => c.t === 0 && c.reg === 0 && c.z > 64 && c.y < 30 && c.y > -120 && c.x > -125)
      ?.id ?? 0,
  )
  sliders()
  legend()
  layers()
  status(running)
  id('modelDetail').textContent = input ? '사용자 좌표' : '무작위 혼합 · 시드 ' + sim.cfg.seed
  id('meanLine').innerHTML = ''
}
function record() {
  const c = active()
  const item = {
    time: sim.time,
    id: c.uid + 1,
    type: codes[c.t],
    x_um: c.x,
    y_um: c.y,
    z_um: c.z,
    speed_um_min: c.speed * 60,
    region: zones[c.reg],
    scale: sim.scale,
    CCL19: c.ligand[3],
    strain: c.strain,
    tension: c.tension,
    CCL21: c.ligand[0],
    CXCL13: c.ligand[1],
    IL6: c.ligand[2],
    partner: c.partner ? c.partner.uid + 1 : null,
    paired_s: c.duration,
    ICOS: c.icos,
    CD40: c.cd40,
    IL21: c.il21,
    help: c.help,
    support: c.support,
  }
  c.signal.forEach((v, i) => (item[signalNames[i]] = v))
  c.rna.forEach((v, i) => (item[genes[i]] = v))
  if (view.track.length >= 3600) view.track.shift()
  view.track.push(item)
  view.history.push(c.signal.slice())
  view.trail.push([c.x, c.y, c.z])
  if (view.history.length > 75) view.history.shift()
  if (view.trail.length > 600) view.trail.shift()
}
function advance() {
  const a = active(),
    count = sim.cells.length
  sim.step()
  view.tracers.step(sim)
  if (a === sim.cells[a.id]) {
    view.selected = a.id
    record()
  } else {
    view.archived = view.track.slice()
    select(0)
    status(false)
    notify('선택 세포가 유출되었습니다. 직전 궤적은 내보내기에서 저장할 수 있습니다.')
  }
  if (sim.cells.length !== count || sim.time % 10 === 0) {
    const tally = types.map(() => 0)
    for (const c of sim.cells) tally[c.t]++
    id('count').textContent = num(sim.cells.length)
    $$('#legend .mono').forEach((e, i) => (e.textContent = num(tally[i])))
  }
  dirty = infoDirty = true
}
function spark(vals, col, w = 124, range = 0.033) {
  let mx = Math.max(...vals),
    mn = Math.min(...vals),
    span = Math.max(range, (mx - mn) * 1.19),
    mid = (mx + mn) / 2
  if (vals.length === 1) vals = [...vals, ...vals]
  const d = vals
    .map(
      (v, i) =>
        (i ? 'L' : 'M') +
        ((w * i) / (vals.length - 1)).toFixed(1) +
        ',' +
        (12 - (20 * (v - mid)) / span).toFixed(2),
    )
    .join('')
  return `<path d="${d} L${w},24 L0,24 Z" fill="${col}13"/><path d="${d}" stroke="${col}" fill="none" stroke-width="1.55" vector-effect="non-scaling-stroke" stroke-linejoin="round" />`
}
function row(k, v) {
  return '<div class="row"><span>' + k + '</span><span>' + v + '</span></div>'
}
function inspect() {
  const c = active()
  if (c.t === 5)
    id('cellTitle').textContent = sim.cfg.mechanism
      ? ['TRC hi', 'TRC lo', 'MRC 유사', 'FDC 유사'][c.sub]
      : 'FRC v2'
  if (sim.cfg.primed && c.t < 2 && c.tag) id('cellTitle').style.color = colors[c.t]
  id('position').innerHTML =
    row('주변 구조', zones[c.reg]) +
    row(
      '좌표 (x, y, z)',
      `<b class="mono">${[c.x, c.y, c.z].map((x) => (x * sim.scale).toFixed(0)).join(', ')}</b> <em>µm</em>`,
    ) +
    row('이동 속도', `<b class="mono">${(c.speed * 60).toFixed(2)}</b> <em>µm/min</em>`) +
    row(
      '국소 유속',
      `<b class="mono">${(sim.hyd.speed[c.idx] / sim.scale).toFixed(3)}</b> <em>µm/s</em>`,
    )
  if (c.t <= 1) id('cellTitle').textContent = cohort(c, sim.cfg)
  id('pairBtn').textContent = c.partner
    ? '상대 세포 ' + code(c.partner) + ' · ' + c.duration + '초 ↗'
    : '접촉과 생존 신호 ↗'
  id('quick').textContent = 'T–B 결합 ' + sim.net.active.length + '쌍 · 실시간 추적 ↗'
  id('signals').innerHTML = signalNames
    .slice(0, 4)
    .map(
      (n, i) =>
        `<button data-s="${i}" title="최근 선택 구간의 상대 활성 · 자동 축척"><span>${n}</span><svg viewBox="0 0 124 24" preserveAspectRatio="none">${spark(
          view.history.map((a) => a[i]),
          sigColors[i],
        )}</svg><span class="mono" style="color:${sigColors[i]}">${c.signal[i].toFixed(2)}</span></button>`,
    )
    .join('')
  const h0 = sim.history.at(-1)
  id('tissueStats').innerHTML =
    row('T–B 결합 · 10분 이상 누계', sim.net.active.length + '쌍 / ' + sim.net.long + '건') +
    row('FDC 유사 · B 주변 B', h0.fdc + '개 / ' + (h0.b_pp == null ? '—' : h0.b_pp.toFixed(2) + ' %p')) +
    row('HEV 유입 · 림프동 유출', '+' + sim.arrivals + '  /  −' + sim.departures) +
    row(
      '동종 쌍 · 무작위 기대',
      h0.same === null ? '—' : h0.same.toFixed(1) + ' / ' + h0.expected.toFixed(1) + '%',
    ) +
    row('소포 후보 · 지속 (' + sim.scanTime / 60 + '분)', h0.candidate + ' / ' + h0.persistent + '개')
  id('time').textContent = formatTime(sim.time)
  const h = sim.history.slice(-100).map((s) => s.sep ?? 0)
  id('meanLine').innerHTML = spark(h, '#50e2ce', 220, 0.02)
  id('trace').title =
    '10초 간격 기록 · ' + formatTime(h0.time) + ' · 클릭하면 현재 시점의 분리도를 검정합니다.'
  id('mean').textContent = h0.sep == null ? '—' : h.at(-1).toFixed(2) + ' %p'
  if (id('scaleHi')) id('scaleHi').textContent = limits()[1]
}
id('signals').onclick = (e) => {
  const b = e.target.closest('button')
  if (b) mode(2, +b.dataset.s)
}
function limits() {
  const i = view.channel
  if (view.mode === 1 && i >= 5)
    return ['0', Math.max(...(i === 8 ? sim.net.capacity : sim.net.chem[i - 5])).toFixed(2) + ' 지수']
  if (view.mode === 1)
    return [
      '0',
      i ? Math.max(...sim.c[i - 1]).toFixed(2) + ' nM' : (sim.hyd.max / sim.scale).toFixed(2) + ' µm/s',
    ]
  if (view.mode === 4)
    return [
      ['0', '0.18+'],
      ['−7%', '+7%'],
      ['0', '1'],
      ['0', '1'],
    ][i]
  return ['0', '1']
}
function mode(n, i = 0) {
  mobileClose()
  view.mode = n
  view.channel = i
  dirty = true
  $$('#modes button').forEach((b, j) => b.classList.toggle('active', n === j))
  const key = id('fieldKey')
  key.hidden = !n
  if (!n) return
  if (n === 7) {
    key.innerHTML =
      '<div class="fdckey"><span style="color:#43e5e0">● 도움 T세포</span>　<span style="color:#b294ff">● B세포</span><br>회색 ○ 인식 초기<br><span style="color:#85eadb">청록 ○ 30초 이상</span><br><span style="color:#ffe5a1">금색 ○ 10분 이상</span><br><button class="textBtn" id="jumpPair">결합 확대 ↗</button></div>'
    id('jumpPair').onclick = () => {
      const pairs = sim.net.active
      if (pairs.length) focusPartner(pairs[0].b)
      else notify('현재 결합 중인 쌍이 없습니다.')
    }
    return
  }
  if (n === 6) {
    key.innerHTML =
      '<div class="fdckey"><b style="color:#ffc071">● FDC 유사</b>　<span style="color:#ff8095">● MRC</span><br><span style="color:#43e5e0">● TRC hi</span>　<span style="color:#7eabff">● TRC lo</span><br><span style="color:#b294ff">● B세포</span>　○ 소포 후보<br>점선 · 일시　실선 · 지속<br><button class="textBtn" id="scanShow">최근 검출 결과 ↗</button></div>'
    id('scanShow').onclick = showScan
    return
  }
  if (n === 5) {
    key.innerHTML =
      '<div class="flex between"><span style="color:#43e5e0">T 우세</span><span style="color:#b294ff">B 우세</span></div><div class="ramp" style="background:linear-gradient(90deg,#43e5e0,#243040,#b294ff)"></div>주변 27칸의 세포 비율'
    return
  }
  const arr = [
      null,
      fields,
      signalNames,
      genes,
      ['FRC 연결 장력', '연결 변형률', '국소 B 지지', '기계 감지'],
    ][n],
    lim = limits()
  key.innerHTML = `<select aria-label="시각화 대상">${arr.map((s, j) => '<option value="' + j + '" ' + (j === i ? 'selected' : '') + '>' + s + (n === 3 ? ' · 지수' : '') + '</option>').join('')}</select><div class="ramp" ${n === 1 ? 'style="background:linear-gradient(90deg,transparent,' + ['#31c4e3', '#30d9ed', '#b892ff', '#ffab5e', '#9ce892', '#6debd0', '#ffb269', '#dc7bc9', '#64c9ff'][i] + ')"' : ''}></div><div class="row mono"><span>${lim[0]}</span><span id="scaleHi">${lim[1]}</span></div>`
  if (n === 1 && i > 0 && i <= 4)
    key.insertAdjacentHTML(
      'beforeend',
      '<div class=muted style="font-size:10px;margin-top:5px">흰 점 · 수동 추적 입자</div>',
    )
  key.querySelector('select').onchange = (e) => mode(n, +e.target.value)
}
$$('#modes button').forEach((b) => (b.onclick = () => mode(+b.dataset.m)))
const zoom = (x) => {
  view.zoom = clamp(view.zoom * x, 0.45, 5)
  view.cx *= x
  view.cy *= x
  view.cache = null
  dirty = true
}
id('plus').onclick = () => zoom(1.2)
id('minus').onclick = () => zoom(1 / 1.2)
id('home').onclick = () => {
  view.reset()
  dirty = true
}
id('full').onclick = () => {
  const wide = $('main').classList.toggle('wide')
  id('full').innerHTML = icon(wide ? 'Minimize2' : 'Maximize2')
  dirty = true
}
function center() {
  view.cut = 100
  view.zoom = 2.6
  view.cx = view.cy = 0
  view.setup()
  const c = active(),
    p = view.P(c.x, c.y, c.z)
  view.cx = view.ox - p[0]
  view.cy = view.oy - p[1]
  view.cache = null
  dirty = true
  mobileClose()
}
id('target').onclick = center
for (const [k, d] of [
  ['prev', -1],
  ['next', 1],
])
  id(k).onclick = () => {
    const n = sim.cells.length
    for (let i = 1; i <= n; i++) {
      const j = (view.selected + i * d + n) % n
      if (view.visible[sim.cells[j].t]) {
        select(j)
        break
      }
    }
    if (view.zoom > 1.1) center()
  }
const vol = id('volume'),
  tip = id('tip')
vol.onwheel = (e) => {
  e.preventDefault()
  zoom(Math.exp(-clamp(e.deltaY, -110, 110) * 0.0017))
}
vol.onpointerdown = (e) => {
  vol.setPointerCapture(e.pointerId)
  mouse = { x: e.clientX, y: e.clientY, total: 0 }
  tip.hidden = true
}
vol.onpointermove = (e) => {
  if (mouse) {
    const dx = e.clientX - mouse.x,
      dy = e.clientY - mouse.y
    if (e.shiftKey) {
      view.cx += dx
      view.cy += dy
    } else {
      view.yaw += dx * 0.008
      view.pitch += dy * 0.008
    }
    mouse.x = e.clientX
    mouse.y = e.clientY
    mouse.total += Math.abs(dx) + Math.abs(dy)
    dirty = true
    view.cache = null
  } else {
    const i = view.pick(e.offsetX, e.offsetY)
    tip.hidden = i < 0
    if (i >= 0) {
      const c = sim.cells[i]
      tip.textContent = types[c.t] + ' · ' + code(c)
      tip.style.left = Math.min(e.offsetX + 12, view.w - 155) + 'px'
      tip.style.top = Math.max(7, e.offsetY - 40) + 'px'
    }
  }
}
vol.onpointerleave = () => (tip.hidden = true)
vol.onpointerup = (e) => {
  if (mouse && mouse.total < 5) {
    const i = view.pick(e.offsetX, e.offsetY)
    if (i >= 0) {
      select(i)
      if (innerWidth <= 900) mobile('right')
    }
  }
  mouse = null
}
vol.onpointercancel = () => (mouse = null)
id('play').onclick = () => status(!running)
id('speed').onchange = (e) => (speed = +e.target.value)
id('step').onclick = () => {
  status(false)
  advance()
}
id('restart').onclick = () => {
  init(sim.cfg, custom)
  notify('현재 조건으로 처음부터 시작했습니다.')
}
id('default').onclick = () => {
  for (const k of keys) setParam(k, defaults[k])
  sliders()
  notify('물리 조건을 기본값으로 복원했습니다.')
}
function mobileClose() {
  $$('aside').forEach((a) => a.classList.remove('open'))
  id('shade').hidden = true
}
function mobile(k) {
  mobileClose()
  id(k).classList.add('open')
  id('shade').hidden = false
}
id('mobileL').onclick = () => mobile('left')
id('mobileR').onclick = () => mobile('right')
id('shade').onclick = mobileClose
window.onkeydown = (e) => {
  if (dlg.open) return
  if (e.code === 'Space' && !['INPUT', 'SELECT', 'BUTTON'].includes(e.target.tagName)) {
    e.preventDefault()
    status(!running)
  }
  if (e.key === 'Escape') {
    mobileClose()
    $('main').classList.remove('wide')
    id('full').innerHTML = icon('Maximize2')
  }
}
new ResizeObserver(() => (dirty = true)).observe(vol)
function frame(t) {
  requestAnimationFrame(frame)
  if (document.hidden) {
    prev = t
    return
  }
  if (running && !dlg.open) {
    acc += Math.min(0.25, (t - prev) / 1000) * speed
    const start = performance.now()
    while (running && acc >= DT && performance.now() - start < 33) {
      acc -= DT
      advance()
    }
    acc = Math.min(2 * DT, acc)
  }
  prev = t
  if (dirty && t - perf > 28) {
    view.draw(sim)
    dirty = false
    perf = t
  }
  if (infoDirty && (!running || t - (frame.last || 0) > 148)) {
    inspect()
    infoDirty = false
    frame.last = t
  }
}
function nav(tab) {
  $$('nav button').forEach((b) => b.classList.toggle('active', b.dataset.tab === tab))
}
function open(title, html, large = false, tab = 'sim') {
  mobileClose()
  cleanup?.()
  cleanup = null
  nav(tab)
  if (!dlg.open) {
    pausedBefore = running
    status(false)
    tip.hidden = true
  }
  dlg.classList.toggle('large', large)
  id('dlgTitle').textContent = title
  body.innerHTML = html
  if (!dlg.open) dlg.showModal()
  dlg.scrollTop = 0
}
const close = () => dlg.close()
id('close').onclick = close
dlg.onclose = () => {
  cleanup?.()
  cleanup = null
  nav('sim')
  status(pausedBefore)
}
dlg.onclick = (e) => {
  if (e.target === dlg) {
    const r = dlg.getBoundingClientRect()
    if (e.clientX < r.left || e.clientX > r.right || e.clientY < r.top || e.clientY > r.bottom) close()
  }
}
const hydText = () =>
  '림프 유입 ' +
  ((sim.hyd.influx * sim.scale) / 1e3).toFixed(2) +
  ' · 림프 유출 ' +
  ((sim.hyd.outflux * sim.scale) / 1e3).toFixed(2) +
  ' · 혈관 흡수 ' +
  ((sim.hyd.absorbed * sim.scale) / 1e3).toFixed(2) +
  ' pL/s'
id('slice').onclick = () => {
  open(
    '단면과 표시 설정',
    '<div class="group" id="sliceGroup"></div><p>카메라 가까이에 있는 세포부터 숨깁니다. 격자 계산과 전체 세포 수는 유지됩니다.</p><button class="primary" id="see">3D 화면으로 돌아가기</button>',
  )
  slider(
    'cut',
    id('sliceGroup'),
    view.cut,
    (v) => {
      view.cut = v
      view.cache = null
      dirty = true
    },
    ['깊이 절단면', -80, 100, 1, '%'],
  )
  id('see').onclick = close
}
id('find').onclick = () => {
  open(
    '세포 번호 검색',
    `<form id="lookup"><p>세포 ID 뒤의 숫자를 입력하세요. 유출된 번호는 검색할 수 없습니다.</p><div class="flex"><input id="lookupId" required type="number" min="1" value="${active().uid + 1}"><button class="primary">선택하고 확대</button></div></form>`,
  )
  id('lookup').onsubmit = (e) => {
    e.preventDefault()
    const c = sim.cells.find((q) => q.uid === +id('lookupId').value - 1)
    if (!c) {
      id('lookupId').setCustomValidity('현재 조직에 없는 번호입니다.')
      id('lookupId').reportValidity()
      id('lookupId').oninput = () => id('lookupId').setCustomValidity('')
      return
    }
    select(c.id)
    center()
    close()
  }
}
id('advanced').onclick = () => {
  open(
    '고급 설정',
    `<div class="group" id="more"></div><p class="muted" id="hyd">${hydText()}</p><hr><h4>초기 조건</h4><p>아래 설정은 새 실행을 시작할 때 적용됩니다. 초기 세포 유형과 위치는 독립적으로 뽑습니다.</p><form id="newrun" class="group"><div class="flex between"><label>난수 시드　<input required id="seed" type="number" min="1" max="4294967295" value="${sim.cfg.seed}"></label><label>세포 수　<input required id="countN" type="number" min="100" max="10000" value="${sim.initial}" ${custom ? 'disabled' : ''}></label></div>
  ${custom ? '<p>가져온 좌표가 적용되어 있습니다. <button id="clearCustom" type="button" class="outline">기본 모델 복원</button></p>' : ''}<div class="flex end"><button class="outline" type="button" id="back">현재 실행 유지</button><button class="primary">새 실행 시작</button></div></form>`,
  )
  keys.slice(5).forEach((k) => slider(k, id('more'), sim.cfg[k], (v) => setParam(k, v)))
  id('back').onclick = close
  if (custom)
    id('clearCustom').onclick = () => {
      init()
      close()
    }
  id('newrun').onsubmit = (e) => {
    e.preventDefault()
    init({ ...sim.cfg, seed: +id('seed').value, n: +id('countN').value }, custom)
    close()
  }
}
import { paired, met, summary } from './experiment.js'
const options = (arr, n = 0) =>
  arr.map((a, i) => `<option value="${i}" ${i === n ? 'selected' : ''}>${a}</option>`).join('')
const saveFile = (filename, text, mime = 'text/csv') => {
  const url = URL.createObjectURL(
    new Blob([mime === 'text/csv' ? '\uFEFF' : '', text], { type: mime + ';charset=utf-8' }),
  )
  const a = document.createElement('a')
  a.href = url
  a.download = filename
  a.click()
  setTimeout(() => URL.revokeObjectURL(url), 6000)
}
const saveJson = (name, obj) => saveFile(name, JSON.stringify(obj, null, 2), 'application/json')
id('save').onclick = () => {
  open(
    '결과 내보내기',
    `<h4>시뮬레이션 시간 ${formatTime(sim.time)} · ${num(sim.cells.length)}개 세포</h4><p>일시 정지된 현재 상태를 이 기기에 저장합니다.</p>
  <button class="textBtn" id="contactsFile">T–B 결합 시간 · 상대 ID CSV ${icon('Download')}</button>
  <button class="textBtn" id="snap">${icon('FileText')}세포별 위치 · 신호 · 반응 CSV ${icon('Download')}</button>
  <button class="textBtn" id="objects">소포 후보 위치 · 크기 CSV ${icon('Download')}</button><button class="textBtn" id="edgeCSV">${icon('Network')}FRC 연결 · 장력 CSV ${icon('Download')}</button>
  ${view.archived ? '<button class="textBtn" id="exited">직전 유출 세포 궤적 CSV</button>' : ''}
  <button class="textBtn" id="gridCSV">${icon('Waves')}격자별 압력 · 유속 · 농도 CSV ${icon('Download')}</button>
  <button class="textBtn" id="track">${icon('LocateFixed')}선택 세포 궤적 및 신호 CSV ${icon('Download')}</button>
  <button class="textBtn" id="hist">${icon('ChartNoAxesCombined')}집단 지표 시계열 CSV ${icon('Download')}</button>
  <button class="textBtn" id="json">${icon('Settings2')}실행 설정 및 변경 이력 JSON ${icon('Download')}</button>
  <button class="textBtn" id="png">${icon('Image')}3D 화면 PNG ${icon('Download')}</button>
  <p class="muted">score는 모형의 상대 반응입니다. 세포 CSV는 기준 좌표와 팽창을 적용한 world 좌표를 함께 제공합니다. 집단 지표는 10초 간격이며 선택 세포 기록은 선택 이후 최근 2시간 이내입니다. JSON을 다시 열면 현재 설정으로 0초부터 시작합니다. 이전 상태는 소스에 포함된 재생 스크립트로 복원할 수 있습니다.</p>`,
  )
  const base = 'LN-' + sim.cfg.seed + '-' + sim.time + 's-'
  id('contactsFile').onclick = () => saveFile(base + 'couples.csv', pairFile(sim))
  id('objects').disabled = !sim.regions.length
  id('objects').onclick = downloadScan
  id('snap').onclick = () => saveFile(base + 'cells.csv', snapshot(sim))
  if (id('exited')) id('exited').onclick = () => saveFile(base + 'exited.csv', asCSV(view.archived))
  id('edgeCSV').disabled = !sim.edges.length
  id('edgeCSV').onclick = () =>
    saveFile(
      base + 'springs.csv',
      asCSV(
        sim.edges.map((e) => ({
          time: sim.time,
          uid1: e.a.uid + 1,
          uid2: e.b.uid + 1,
          initial_um: e.d,
          rest_um: e.rest,
          strain: e.strain,
          tension: e.force,
        })),
      ),
    )
  id('gridCSV').onclick = () =>
    saveFile(
      base + 'grid.csv',
      asCSV(
        grid.active.map((i) => {
          const [x_um, y_um, z_um] = grid.pos[i],
            h = sim.hyd
          return {
            time_s: sim.time,
            x_um,
            y_um,
            z_um,
            region: zones[grid.region[i]],
            port: grid.port[i],
            blood: grid.blood[i],
            exit: grid.exit[i],
            scale: sim.scale,
            CCL19_nM: sim.c[3][i],
            p_mPa: h.P[i],
            ux_um_s: h.v[0][i] / sim.scale,
            uy_um_s: h.v[1][i] / sim.scale,
            uz_um_s: h.v[2][i] / sim.scale,
            CCL21_nM: sim.c[0][i],
            bound_CCL21_nM: sim.bound[i],
            CXCL13_nM: sim.c[1][i],
            IL6_nM: sim.c[2][i],
            IL7_index: sim.net.chem[0][i],
            BAFF_index: sim.net.chem[1][i],
            EBI2_ligand: sim.net.chem[2][i],
            LV_capacity: sim.net.capacity[i],
            LV_vegf: sim.net.positive[i],
            LV_inhibition: sim.net.negative[i],
            permeability_multiplier: sim.net.mult[i],
            cells: sim.total[i],
          }
        }),
      ),
    )
  id('track').onclick = () => saveFile(base + 'track.csv', asCSV(view.track))
  id('hist').onclick = () => saveFile(base + 'history.csv', asCSV(sim.history))
  id('json').onclick = () =>
    saveJson(base + 'config.json', {
      version: 4,
      config: sim.cfg,
      initialConfig: share,
      initialCells: custom,
      time: sim.time,
      events,
    })
  id('png').onclick = () => {
    view.draw(sim)
    const can = document.createElement('canvas')
    can.width = vol.width
    can.height = vol.height
    const c = can.getContext('2d')
    c.fillStyle = '#0a1423'
    c.fillRect(0, 0, can.width, can.height)
    c.drawImage(vol, 0, 0)
    c.scale(view.d, view.d)
    c.fillStyle = 'white'
    c.font = '14px Inter,sans-serif'
    const item = [
      '세포 유형',
      fields[view.channel],
      signalNames[view.channel],
      genes[view.channel],
      'FRC 역학',
      '이웃 분포',
      'FDC·소포',
      'T–B 결합',
    ][view.mode]
    c.fillText(
      'Lymphverve   /   ' + item + '   /   ' + formatTime(sim.time) + '   /   가상 모델',
      18,
      30,
    )
    const a = document.createElement('a')
    a.download = base + 'volume.png'
    a.href = can.toDataURL()
    a.click()
  }
}
id('sigInfo').onclick = () => {
  const c = active()
  open(
    '국소 환경과 신호 · ' + code(c),
    `<div class="group"><div class="panel"><h4>세포 주변 농도 · 모델 단위 nM</h4>${c.ligand.map((a, k) => row(fields[k + 1], a.toFixed(4))).join('')}</div>
  <div class="panel"><h4>수용체 및 세포 내 상대 활성</h4>${[...c.recept, ...c.signal].map((a, k) => row(['CCR7', 'CXCR5', ...signalNames][k], a.toFixed(4))).join('')}</div></div>
  <p>CCL19·CCL21–CCR7과 CXCL13–CXCR5 점유율, 접촉과 압박이 ERK·AKT 등에 반영됩니다. IL-6은 STAT3로 연결됩니다. T세포의 LCK 항은 항원 특이성을 모르는 상태에서 접촉을 대리 변수로 씁니다.</p><p class="muted">신호 그래프는 선택 이후 최근 150초 이내를 자동 축척합니다. 활성은 무차원 0~1이며 실측 인산화율과 다릅니다. 수용체 발현과 반응 시간은 가정값입니다.</p><button id="protLink" class="outline">단백질 구조 보기</button>`,
  )
  id('protLink').onclick = () => protein(0)
}
function protein(i) {
  const a = af[i],
    c = active(),
    p = a.confidence.reduce((x, y) => x + y) / a.xyz.length
  open(
    'AlphaFold · 사람 단백질 참조',
    `<div class="flex between"><select id="which">${options(
      af.map((s) => s.name + ' · ' + s.uid),
      i,
    )}</select><button id="molPlay" class="outline">동역학 정지</button></div>
  <p>마우스의 신호 계산과 분리된 사람 단백질 구조입니다.</p>
  <canvas id="mol" width="980" height="540"></canvas>
  <div class="legend"><span>pLDDT</span><span style="color:#4c95fc">≥90</span><span style="color:#69e5f8">70–90</span><span style="color:#ffdb64">50–70</span><span style="color:#ff8751">&lt;50</span></div>
  <div class="flex between"><p class="muted">Cα ${a.xyz.length}개 · 평균 pLDDT ${p.toFixed(1)}</p><span>초기 대비 RMSD　<strong id="rms" class="mono">0 Å</strong></span></div>
  <div id="heatControl"></div><p>구조를 드래그해 회전합니다. 인접 잔기의 탄성력, 비결합 접촉의 12–6 퍼텐셜, 열 잡음을 포함한 과감쇠 Langevin 근사를 실행합니다. 시간 단위와 에너지는 상대값입니다.</p>
  <p class="muted">사람 키나아제 3종의 예측 구조만 포함합니다. pLDDT는 국소 구조 신뢰도입니다. 결합력이나 촉매 속도를 구조에서 추론하지 않으며, 분자 모형은 세포 신호와 별도로 동작합니다. <a href="https://alphafold.ebi.ac.uk/entry/${a.uid}" target="_blank" rel="noreferrer">AlphaFold DB 원본 ↗</a></p>`,
    true,
  )
  const m = molecule(id('mol'), a)
  cleanup = () => m.stop()
  id('which').onchange = (e) => protein(+e.target.value)
  id('molPlay').onclick = (e) => (e.target.textContent = m.toggle() ? '동역학 정지' : '동역학 재생')
  slider('heat', id('heatControl'), 1, (v) => m.heat(v), ['열 잡음 분산', 0, 2, 0.1, '×'])
}
id('protein').onclick = () => protein(0)
import { readCloud, profile } from '../mouse/reference.js'
function data(k = 7) {
  const labels = [
    '논문 14편',
    '기전과 한계',
    '자료 불러오기',
    '추가 자료',
    '사람 절편 참조',
    '외부 검증',
    '마우스 아틀라스',
    'v4 상호작용',
  ]
  open(
    '연구 자료',
    `<div class="dlgTabs">${labels.map((v, i) => `<button class="${k === i ? 'active' : ''}">${v}</button>`).join('')}</div><div id="detail"></div>`,
    true,
    'data',
  )
  $$('.dlgTabs button').forEach((b, i) => (b.onclick = () => data(i)))
  const el = id('detail')
  if (k === 7) references(el, saveFile)
  else if (k === 6) {
    sources(el, saveFile)
  } else if (k === 1) {
    el.innerHTML = principles + '<h4>이전 v3 모형 · 기준 비교</h4>' + logic
  } else if (k === 0) {
    el.innerHTML =
      '<p>v2에서 반영한 첨부 논문 14편입니다. v3의 FRC 아형 및 FDC 성숙 가설은 마우스 아틀라스 탭에 정리했습니다.</p>' +
      library(evidence)
  } else if (k === 3) {
    el.innerHTML = panels(k)
  } else if (k === 5) {
    el.innerHTML = `<h4>독립 3D 좌표와 나란히 비교</h4>
    <p>현재 시뮬레이션을 유지한 채 마우스 림프절의 독립 표본에서 거리에 따른 B·T 분리도를 계산합니다. 초기화에 쓰지 않은 단일 표본을 사용하세요. 한 행이 한 세포인 CSV가 필요합니다.</p>
    <div class="panel"><code>type,x_um,y_um,z_um</code><p>유형 T와 B만 비교합니다. 좌표 원점은 자유이고 단위는 µm입니다. 내보낸 세포 CSV에서는 팽창을 반영한 world 좌표를 우선합니다. 두 유형을 합쳐 최대 10,000개, 파일 크기 20 MB까지 지원합니다.</p>
    <button class="primary" id="compareFile">비교용 CSV 선택</button><input hidden type="file" accept=".csv" id="cloud"></div>
    <div id="external"></div><p class="muted">전체 세포 수에서 계산한 각 표본의 무작위 기대값을 뺍니다. 겹치지 않는 거리 구간별로 비교합니다. 시야, 검출률, 림프절 종류와 조직 상태를 맞춰야 합니다. 2D 절편과 혼합 스폿은 직접 비교 대상에서 제외하세요. 이 기능은 모델 계수나 세포 배치를 바꾸지 않습니다.</p>`
    const input = id('cloud'),
      target = id('external')
    id('compareFile').onclick = () => {
      input.value = ''
      input.click()
    }
    input.onchange = async () => {
      const f = input.files[0]
      if (!f) return
      try {
        if (f.size > 20000000) throw Error('20 MB 이하의 파일을 사용하세요.')
        const pts = readCloud(await f.text())
        if (!target.isConnected) return
        const a = profile(sim.cells, sim.scale),
          b = profile(pts)
        const fmt = (v) => (v == null ? '—' : v.toFixed(2))
        target.innerHTML =
          '<h4>분리도 · %p</h4><p>모형 ' +
          formatTime(sim.time) +
          '　B ' +
          a[0].nB +
          ' / T ' +
          a[0].nT +
          '　　 외부 표본　B ' +
          b[0].nB +
          ' / T ' +
          b[0].nT +
          '</p><table><tr><th>거리 µm</th><th>모형</th><th>외부 표본</th><th>모형 − 외부</th></tr>' +
          a
            .map(
              (v, i) =>
                '<tr><td>' +
                v.lo_um +
                '–' +
                v.hi_um +
                '</td><td>' +
                fmt(v.sep) +
                '</td><td>' +
                fmt(b[i].sep) +
                '</td><td>' +
                fmt(v.sep == null || b[i].sep == null ? null : v.sep - b[i].sep) +
                '</td></tr>',
            )
            .join('') +
          '</table><button class="outline" id="refCSV">표본별 결과 CSV</button>'
        id('refCSV').onclick = () =>
          saveFile(
            'external-comparison.csv',
            asCSV(
              [a, b].flatMap((x, j) =>
                x.map((v) => ({
                  sample: j ? 'external' : 'simulation',
                  time_s: j ? null : sim.time,
                  ...v,
                })),
              ),
            ),
          )
      } catch (e) {
        target.textContent = e.message
      }
    }
  } else if (k === 4) {
    const humanTypes = types.map((v, i) => (i === 5 ? '기질·내피세포' : v))
    el.innerHTML = `<div class="grid2"><div><canvas id="tissue" width="600" height="600"></canvas><div class="flex between" style="margin-top:12px"><select id="layer">${options(['세포 유형별 비율', '유전자 구역 평균', '조직 이미지'])}</select><select id="what"></select></div><p class="note">관찰한 2D 절편 · H&amp;E 및 공간 전사체 분석 결과</p></div>
    <div><h4>10x Visium · 사람 림프절</h4><p>일치하는 3,991개 지점 중 하나를 클릭하세요. 마우스의 초기화, 신호, 발현 계산에서 제외한 사람 참조입니다. 가상 세포와 실제 세포의 일대일 대응은 없습니다.</p>
    <div id="spot" class="panel"></div><p id="scale" class="muted"></p></div></div>`
    const can = id('tissue'),
      ctx = can.getContext('2d'),
      im = new window.Image(),
      layer = id('layer'),
      what = id('what')
    let a = 0
    function plot() {
      if (!im.naturalWidth) return
      const mode = +layer.value,
        g = +what.value
      ctx.drawImage(im, 0, 0, 600, 600)
      const val = (s) => (mode === 0 ? s[4 + g] / 100 : atlas.means[s[3]][g])
      const mx = mode === 2 ? 1 : Math.max(...atlas.spots.map(val))
      if (mode !== 2) {
        ctx.fillStyle = '#050c1a8c'
        ctx.fillRect(0, 0, 600, 600)
        for (const s of atlas.spots) {
          const t = val(s) / mx
          ctx.fillStyle = 'hsl(' + (245 - 88 * t) + ' 82% ' + (21 + 53 * t) + '%)'
          ctx.beginPath()
          ctx.arc(s[1], s[2], 3.3, 0, 6.29)
          ctx.fill()
        }
      }
      const s = atlas.spots[a]
      ctx.lineWidth = 3
      ctx.strokeStyle = '#ff982e'
      ctx.beginPath()
      ctx.arc(s[1], s[2], 10, 0, 6.29)
      ctx.stroke()
      id('spot').innerHTML =
        '<h4 class="mono">' +
        s[0] +
        '</h4><p>클러스터 ' +
        s[3] +
        (mode === 1 ? ' · ' + atlas.genes[g] + ' ' + val(s).toFixed(2) + ' log1p' : '') +
        '</p>' +
        humanTypes
          .map((t, i) =>
            row(
              '<span style="color:' + colors[i] + '">' + t + '</span>',
              (s[i + 4] / 100).toFixed(1) + ' %',
            ),
          )
          .join('')
      id('scale').textContent =
        mode === 2
          ? '원본 저해상도 조직 이미지입니다.'
          : '남색 0 → 민트 ' +
            mx.toFixed(2) +
            (mode
              ? ' log1p · 10개 구역의 평균값입니다. 개별 지점의 RNA 계수와 다릅니다.'
              : '% · cell2location 하위 5% 분위수 추정량을 7개 군으로 합쳐 정규화했습니다.')
    }
    layer.onchange = () => {
      what.hidden = layer.value === '2'
      what.innerHTML = options(layer.value === '0' ? humanTypes : atlas.genes)
      plot()
    }
    can.onclick = (e) => {
      const x = (e.offsetX * 600) / can.clientWidth,
        y = (e.offsetY * 600) / can.clientHeight
      let best = Infinity
      atlas.spots.forEach((s, i) => {
        const d = (s[1] - x) ** 2 + (s[2] - y) ** 2
        if (d < best) {
          best = d
          a = i
        }
      })
      plot()
    }
    what.onchange = plot
    layer.onchange()
    im.onload = () => {
      if (can.isConnected) plot()
    }
    im.src = tissue
  } else if (k === 2) {
    el.innerHTML = `<h4>초기 세포 좌표 CSV 또는 실행 설정 JSON</h4><p>파일은 브라우저에서만 읽습니다. 유효한 파일을 적용하면 현재 실행이 초기화됩니다. 보존하려면 먼저 결과를 내보내세요.</p>
    <div class="panel"><code>type,x_um,y_um,z_um<br>T,-52,35,60<br>B,64,-138,12</code><p>좌표는 모델 중심 기준 µm 단위입니다. 세포 유형은 ${codes.join(', ')} 중 하나입니다. 쉼표로 구분한 최대 10,000개 행을 받습니다. 최대 10,000개인 세포 CSV도 좌표 입력으로 쓸 수 있습니다. 유형을 직접 지정하면 초기 공간 질서는 입력에서 유래할 수 있습니다.</p></div>
    <p>현재 버전은 원본 H5AD 또는 FASTQ를 브라우저에서 직접 읽지 않습니다. CSV에는 팽창 전의 기준 좌표를 입력하세요. 이전 버전의 사람 자료는 별도 모델에서만 사용합니다.</p>
    <div class="flex"><button class="outline" id="example">예시 CSV 저장</button><button id="choose" class="primary">${icon('Upload')}파일 선택</button></div><div id="pending"></div>`
    id('example').onclick = () =>
      saveFile(
        'example.csv',
        'type,x_um,y_um,z_um\n' +
          sim.cells
            .slice(0, 450)
            .map((c) => [codes[c.t], c.x, c.y, c.z].join(','))
            .join('\n'),
      )
    id('choose').onclick = () => {
      id('file').value = ''
      id('file').click()
    }
    id('file').onchange = async (e) => {
      const f = e.target.files[0],
        msg = id('pending')
      if (!f || !msg) return
      msg.replaceChildren()
      try {
        if (f.size > 20000000) throw Error('20 MB 이하의 파일을 사용하세요.')
        const a = readInput(await f.text()),
          cfg = { ...(a.cfg || sim.cfg) }
        if (a.custom) {
          cfg.n = a.custom.length
        }
        msg.innerHTML =
          '<p>유효한 세포 ' +
          num(cfg.n) +
          '개 · 시드 ' +
          cfg.seed +
          '</p><button id="apply" class="primary">현재 실행을 교체하고 시작</button>'
        id('apply').onclick = () => {
          init(cfg, a.custom)
          pausedBefore = true
          close()
          notify('파일을 적용했습니다.')
        }
      } catch (err) {
        msg.className = 'error'
        msg.textContent = err.message
      }
    }
  }
}
function downloadScan() {
  saveFile(
    'follicles.csv',
    asCSV(
      sim.regions.map(({ ids, ...o }) => ({
        time_s: sim.scanTime,
        ...o,
        core_ids: ids.map((i) => i + 1).join('|'),
      })),
    ),
  )
}
function showScan() {
  const f = (v) => v.toFixed(1)
  open(
    '소포 후보 · ' + formatTime(sim.scanTime),
    '<p>2분 간격으로 판정합니다. 3회 연속이면 지속 후보입니다. 소포 표시는 검출 시점의 위치를 유지합니다.</p>' +
      (sim.regions.length
        ? '<div class="tabScroll"><table><tr><th>번호</th><th>핵심 B</th><th>반경 µm</th><th>내부 B %</th><th>외부 B %</th><th>연속 횟수</th><th>FDC 인접 수</th></tr>' +
          sim.regions
            .map(
              (o, i) =>
                '<tr>' +
                [i + 1, o.core, f(o.R), f(o.inside * 100), f(o.outside * 100), o.streak, o.fdc]
                  .map((n) => '<td>' + n + '</td>')
                  .join('') +
                '</tr>',
            )
            .join('') +
          '</table></div><button class="outline" id="scanDl">후보 CSV</button>'
        : '<div class="panel">현재 시점에 기준을 통과한 후보가 없습니다.</div>') +
      '<button id="showStudy" class="textBtn">이전 v3의 소포 검증 110회 보기</button>',
  )
  if (id('scanDl')) id('scanDl').onclick = downloadScan
  id('showStudy').onclick = spatialExamples
}
id('info').onclick = () =>
  open(
    '시뮬레이터 사용 안내',
    `<p>v4 기본값은 항원 경험 B세포와 미리 준비된 도움 T세포가 포함된 시나리오입니다. 두 집단을 제외하려면 항원 경험 집단을 0으로 바꾸고 재시작하세요. 이 경우에도 IFN-γ를 공급하는 별도 효과기 T세포는 남습니다.</p><h4>1　조직 내부 탐색</h4><p>드래그로 회전하고 휠로 확대합니다. Shift를 누르고 드래그하면 화면이 이동합니다. 표시 레이어 옆 설정에서 깊이 단면을 조절하세요. 유체·농도에서 물질을 선택하면 브라운 운동과 유속에 따라 이동하는 흰 추적 입자가 나타납니다.</p>
<h4>2　세포 하나 추적</h4><p>세포를 클릭한 뒤 분석 창의 조준 아이콘을 누르면 확대됩니다. 궤적을 켜고 세포 내 신호나 유전자 이름을 누르면 지도를 볼 수 있습니다. 선택이 바뀌면 추적 기록이 다시 시작됩니다.</p>
<h4>3　물리 조건 비교</h4><p>일시 정지 후 2초씩 진행하거나 배속을 바꿔 관찰하세요. 실제 속도는 CPU에 따라 달라집니다. FDC·소포에서 아형과 후보를 봅니다. 상호작용에서 주 분석 48회, 소포 재검증 18회, 결합 시간 추가 실험 3회를 비교하세요. T–B 결합에서 결합 시간을 관찰합니다. FRC 신호 국소성을 0으로 설정하면 같은 시점의 분비 지지 신호를 다른 FRC로 재배정합니다. 시간 옆 분리도를 누르면 무작위 대조를 계산합니다.</p>
<p class="muted">상태는 이 창의 메모리에만 남습니다. 내보내기로 저장하세요. 의학적 판단에 사용할 수 없는 가설 탐색용 축소 모형입니다.</p><button class="outline" id="modelHelp">모델과 한계 보기</button>`,
  )
document.addEventListener('click', (e) => {
  if (e.target.id === 'modelHelp') data(1)
})
import { stratified, lineage } from '../mouse/checks.js'
import { lab, cohort, pairFile, references, principles, samplesFor } from './lab.js'
import { study, sources, logic } from '../follicle/study.js'
import { phenotypes } from '../follicle/stroma.js'
const samples = samplesFor(defaults)
let last = samples[0],
  latest = null
function focusPartner(c) {
  select(c.id)
  mode(7)
  center()
  view.show[3] = true
  layers()
  if (dlg.open) close()
}
function signalPanel(c) {
  const f = (v) => v.toFixed(3)
  if (c.t === 5)
    return (
      '<div class="panel"><h4>기질세포 분비·효소 프로필</h4>' +
      row('B세포와 근접한 LT 입력', f(c.directLT)) +
      ['Il7', 'Tnfsf13b', 'Ch25h', 'Cyp7b1', 'Hsd3b7', 'Vegfa', 'Vegfc']
        .map((v, i) => row(v, f(c.marker[i])))
        .join('') +
      '<p>아형 가중 평균입니다. 차단 조건은 분비 단계에 적용합니다.</p></div>'
    )
  if (c.t > 1) return '<p>이 세포는 T–B 결합 대상이 아닙니다. T세포 또는 B세포를 선택해 주세요.</p>'
  return (
    '<div class="panel"><h4>' +
    cohort(c, sim.cfg) +
    '</h4>' +
    row('짝 · 유지 시간', c.partner ? code(c.partner) + ' · ' + c.duration + ' s' : '없음') +
    row('CCR7 · CXCR5 배율', f(c.c7) + ' / ' + f(c.x5)) +
    row(c.t ? 'BAFF-R 반응' : 'IL-7R 반응', f(c.support)) +
    row('생존 지지 지수', f(c.bcl)) +
    (c.t
      ? row('CD40 · IL-21 반응', f(c.cd40) + ' / ' + f(c.il21)) + row('통합 도움 지수', f(c.help))
      : row('ICOS 반응', f(c.icos))) +
    '<p>현재 세포 주변의 신호로 계산한 상대 지수입니다. 생존율과 장기 분화 확률은 추정하지 않습니다.</p></div>'
  )
}
id('pairBtn').onclick = () => {
  const c = active()
  open(
    '세포 상호작용 · ' + code(c),
    signalPanel(c) +
      (c.partner ? '<button class="primary" id="partner">상대 세포로 이동 ↗</button>' : '') +
      ' <button class="outline" id="everyPair">전체 결합 보기</button>',
  )
  if (c.partner) id('partner').onclick = () => focusPartner(c.partner)
  id('everyPair').onclick = () => showLab()
}
function showLab(k = 0) {
  lab(
    sim,
    open,
    saveFile,
    (cfg) => {
      init({ ...defaults, ...cfg })
      mode(7)
      pausedBefore = true
      close()
    },
    focusPartner,
    k,
  )
}
function spatialExamples() {
  study(open, saveFile, (config) => {
    init({ ...defaults, primed: 0, processLT: 0, remodelLV: 0, legacyTie: 1, ...config })
    mode(6)
    pausedBefore = true
    close()
  })
}
id('quick').onclick = () => showLab(0)
$$('nav button')[3].onclick = () => showLab(1)
function typedComparison(rows) {
  const values = rows.map(lineage)
  const fmt = (key) => {
    if (values.some((r) => r[key] == null)) return '—'
    const avg = values.reduce((sum, v) => sum + v[key], 0) / values.length
    return (avg > 0 ? '+' : '') + avg.toFixed(2) + ' %p'
  }
  return (
    '<h4 style="margin-top:16px">유형별 이웃 구성 · 45 µm</h4><div class="flex between"><span style="color:#43e5e0">T 주변의 T　' +
    fmt('t_neighbor_pp') +
    '</span><span style="color:#b294ff">B 주변의 B　' +
    fmt('b_neighbor_pp') +
    '</span></div><p class="muted">각 유형의 이웃을 모두 합친 동종 비율에서 자기 자신을 뺀 전체 동종 구성비를 뺐습니다. 이웃이 많은 세포의 가중치가 크며 구조 보정은 하지 않습니다.</p>'
  )
}
function comparison() {
  open(
    '실험 비교',
    `<p style="margin-top:0">두 조건을 같은 시드와 초기 좌표로 0초부터 계산합니다. 소포 검출은 2분마다 갱신하며 지속 판정에는 최소 4분이 걸립니다. A에는 현재 설정을 사용하고 B에서는 변수 하나만 바꿉니다. 진행 중인 3D 모델의 상태는 보존됩니다.</p>
  <div class="panel"><div class="grid2"><div class="group"><div class="flex between"><select id="variable">${options(
    keys.map((k) => parameters[k][0]),
    0,
  )}</select><span id="condA"></span></div><div id="condB"></div></div>
  <div class="group"><div class="flex"><select id="duration" aria-label="실험 시간"><option value="60">1분</option><option value="300" selected>5분</option><option value="600">10분</option><option value="1200">20분</option></select><select id="rep" aria-label="반복 횟수"><option value="1">시드 1개</option><option value="3" selected>시드 3개</option><option value="5">시드 5개</option></select><label>시드 ${sim.cfg.seed}부터</label></div>
  <button class="primary" id="pairRun">${icon('Play', 15)} 비교 실행</button></div></div>
  <progress id="progress" value="0" max="1" hidden></progress><div class="error" id="expErr"></div></div>
  <div class="flex between" style="margin:18px 0 12px"><div class="flex"><select id="preset" aria-label="표시할 결과">${options(samples.map((x) => x.label + ' 예시'))}<option value="${samples.length}" disabled>최근 실행</option></select><span class="muted" id="resultLabel"></span></div><select id="metric">${options(Object.values(met))}</select></div>
  <div class="panel" id="results"></div>
  <div class="flex end"><button class="outline" id="distExamples">상호작용 대조</button><button class="outline" id="pairSetup">실험 설정 JSON</button><button class="outline" id="pairCSV">${icon('Download')}비교 결과 CSV</button></div>
  <p class="muted">예시는 4,000개 세포와 시드 42–44를 사용한 1분 간격 결과입니다. 소포 후보는 2분마다 갱신됩니다. 최대 분비 배율 4는 가설입니다. B·T 분리도는 거리 45 µm 이내 동종 쌍 비율에서 같은 구성의 무작위 기대값을 뺀 수치입니다. 국소성 0은 분비 지지 신호를 다른 FRC로 옮기는 조건입니다. 표준편차는 시드별 B−A의 변동입니다.</p>`,
    true,
    'compare',
  )
  function variable() {
    const k = keys[+id('variable').value],
      p = parameters[k],
      a = sim.cfg[k]
    id('condA').textContent = 'A　' + a + ' ' + p[4]
    id('condB').innerHTML = ''
    slider('trial', id('condB'), a === p[1] ? p[2] : p[1], () => {}, ['B 조건', ...p.slice(1)])
  }
  id('variable').onchange = variable
  variable()
  let stop = false,
    busy = false
  cleanup = () => (stop = true)
  function draw() {
    const k = Object.keys(met)[+id('metric').value],
      { settings: s, rows, label } = last
    const { times, A, B, diff, sd } = summary(rows, k),
      u = parameters[s.key]
    const v = s.config[s.key],
      all = A.concat(B),
      unit = k === 'sep' || k.endsWith('_pp') ? '%p' : '',
      digits = k === 'sep' || k.endsWith('_pp') || k === 'msd' || k === 'pairs' ? 2 : 4
    const fmt = (x) => (x == null ? '—' : x.toFixed(digits))
    id('preset').options[samples.length].disabled = !latest
    id('preset').value = latest === last ? String(samples.length) : String(samples.indexOf(last))
    id('resultLabel').textContent =
      s.seconds / 60 +
      '분 · 시드 ' +
      s.count +
      '개 · ' +
      (s.initialCells ? '사용자 좌표' : '무작위 혼합')
    const r = id('results')
    if (diff === null) {
      r.textContent = '이 지표에 해당하는 세포가 없습니다.'
      return
    }
    const span = Math.max(0.001, Math.max(...all) - Math.min(...all)),
      lo = Math.min(...all) - 0.15 * span,
      hi = Math.max(...all) + 0.15 * span
    const tx = (i) => 78 + (620 * i) / (times.length - 1),
      ty = (x) => 185 - ((x - lo) / (hi - lo)) * 158
    const path = (a, col) =>
      '<polyline points="' +
      a.map((x, i) => tx(i) + ',' + ty(x)).join(' ') +
      '" fill="none" stroke="' +
      col +
      '" stroke-width="2.7" stroke-linejoin="round"/>'
    r.innerHTML = `<div class="legend"><span style="color:#51e8cd">A　${u[0]} ${v} ${u[4]}</span><span style="color:#b294ff">B　${u[0]} ${s.value} ${u[4]}</span></div>
    <svg class="chart" viewBox="0 0 724 224" font-family="Plex" font-size="12" fill="#a1b0c7">${[0, 0.25, 0.5, 0.75, 1].map((x) => `<line x1="78" x2="698" y1="${185 - 158 * x}" y2="${185 - 158 * x}" stroke="#253246"/><text x="68" text-anchor="end" y="${189 - 158 * x}">${fmt(lo + (hi - lo) * x)}</text><text x="${78 + 620 * x}" y="208" text-anchor="middle">${s.seconds * x}s</text>`).join('')}${path(A, '#51e8cd')}${path(B, '#b294ff')}</svg>
    <div class="flex between"><span>A 종료　<strong class="mono">${fmt(A.at(-1))}</strong></span><span>B 종료　<strong class="mono" style="color:#b294ff">${fmt(B.at(-1))}</strong></span><span>B − A　<b class="mono">${fmt(diff)}${unit}</b></span><span>짝차이 SD　${fmt(sd)}${unit}</span></div>`
  }
  draw()
  id('metric').onchange = draw
  id('preset').onchange = (e) => {
    last = samples[+e.target.value] || latest
    draw()
  }
  id('pairCSV').onclick = () => saveFile('paired.csv', asCSV(last.rows))
  id('distExamples').onclick = () => showLab(1)
  id('pairSetup').onclick = () => saveJson('paired.json', last.settings)
  id('pairRun').onclick = async () => {
    if (busy) {
      stop = true
      return
    }
    const key = keys[+id('variable').value],
      value = +id('r_trial').value,
      config = { ...sim.cfg },
      seconds = +id('duration').value,
      count = +id('rep').value
    id('expErr').textContent = ''
    if (value === config[key]) {
      id('expErr').textContent = 'A와 B가 같습니다. B 조건을 조절하세요.'
      return
    }
    const settings = { config, initialCells: custom, key, value, seconds, count }
    stop = false
    busy = true
    const btn = id('pairRun'),
      pg = id('progress'),
      controls = $$('#body .panel:first-of-type input,#variable,#duration,#rep,#random,#r_trial')
    controls.forEach((c) => (c.disabled = true))
    pg.hidden = false
    pg.value = 0
    btn.textContent = '중단'
    await new Promise((r) => setTimeout(r, 30))
    let rows
    for (const a of paired(config, custom, key, value, seconds, count)) {
      if (stop) break
      rows = a.rows
      pg.value = a.progress
      btn.textContent = '중단　' + Math.round(100 * a.progress) + '%'
      await new Promise((r) => setTimeout(r, 1))
    }
    if (!stop) {
      last = latest = { settings, rows, label: '실행 결과' }
      draw()
    }
    busy = false
    controls.forEach((c) => (c.disabled = false))
    pg.hidden = true
    btn.textContent = '비교 실행'
  }
}
$$('nav button')[0].onclick = () => {
  mobileClose()
  view.reset()
  mode(0)
}
$$('nav button')[1].onclick = comparison
$$('nav button')[2].onclick = () => data()

id('allGene').onclick = () => {
  const c = active()
  open(
    '선택 세포의 반응 · ' + code(c),
    `<p>Fos, Egr1, Socs3, Nfkbia는 ERK, AKT, STAT3, NF-κB의 활성을 시간에 따라 적분한 반응 지수입니다. FRC의 추가 표지는 마우스 기질세포의 발현 프로필로부터 얻은 상대 지수입니다. CXCL13의 추가 배율은 분비에만 적용합니다.</p>
    ${c.t === 5 && sim.cfg.mechanism ? '<div class="panel">' + phenotypes.map((p, i) => row(p, (100 * c.w[i]).toFixed(1) + '%')).join('') + row('LT · TNF 대리 지수', c.lt.toFixed(3) + ' / ' + c.tnf.toFixed(3)) + row('CXCL13 유효 분비 지수', (c.rna[4] * c.multiplier).toFixed(3)) + '</div>' : ''}<p></p>
 ${c.t < 2 || c.t === 5 ? signalPanel(c) : ''}
 <div class="grid2">${c.rna
   .slice(0, c.t === 5 ? (sim.cfg.mechanism ? 10 : 7) : 4)
   .map(
     (v, i) =>
       `<button class="outline" data-g="${i}">${genes[i]}　<strong class="mono">${v.toFixed(3)}</strong>${icon('ArrowUpRight', 14)}</button>`,
   )
   .join('')}</div>
 <p class="muted">0~1 상대 척도입니다. 마우스에서 실측한 RNA 양이나 학습된 단일세포 발현 예측값이 아닙니다. 유전자 이름을 누르면 3D 분포가 표시됩니다.</p>`,
  )
  $$('#body [data-g]').forEach(
    (b) =>
      (b.onclick = () => {
        mode(3, +b.dataset.g)
        close()
      }),
  )
}
id('mechanics').onclick = () => {
  const a = active(),
    m = sim.metrics()
  open(
    '조직 역학과 출입',
    `<div class="group"><div class="panel">
 <h4>세포 수지</h4>${row('초기 + HEV 유입 − 림프동 유출', sim.initial + ' + ' + sim.arrivals + ' − ' + sim.departures + ' = ' + sim.cells.length)}
 ${row('부피 변화', ((sim.scale ** 3 - 1) * 100).toFixed(2) + ' %')}${row('피막 저항 상태', sim.capsule.toFixed(4))}</div>
 <div class="panel"><h4>FRC 연결망</h4>${row('FRC · 연결 수', sim.nodes.length + ' · ' + sim.edges.length)}
 ${row('평균 장력 지수', m.stress.toFixed(4))}${row('평균 기계 감지 지수', m.yap.toFixed(4))}
 ${a.t === 5 ? row('선택 FRC 변형률', (100 * a.strain).toFixed(2) + '%') + row('선택 FRC 수축성', a.tone.toFixed(3)) + row('선택 FRC 지지 신호', a.focus.toFixed(3)) : ''}
 <button id="network" class="textBtn">3D 연결망 보기${icon('ArrowUpRight')}</button></div>
 <div class="panel"><h4>유체 수지</h4><p>${hydText()}</p><p>${sim.hyd.influx > 0 ? '혈관으로 흡수되는 비율은 ' + ((100 * sim.hyd.absorbed) / sim.hyd.influx).toFixed(1) + '%입니다.' : '압력 차가 없어 흡수 비율을 계산하지 않습니다.'} 첨부 6번 논문의 기준 계산은 유입 133 nL/min, 혈관 흡수 약 7%입니다. 압력, 모형 크기, 투과도와 혈관 교환 조건이 달라 이 수치를 재현하지 못합니다.</p><p class="muted">혈관은 압력에 비례해 흡수합니다. 림프구가 드나드는 경로와 유체 교환 항은 별도로 계산합니다. 부피와 장력은 축소 모형의 지수이며 실제 성장률이나 Pa 단위 응력은 아닙니다.</p></div>
 <button class="outline" id="audit">무작위 분포와 비교</button></div>`,
  )
  id('network').onclick = () => {
    mode(4)
    close()
  }
  id('audit').onclick = audit
}
function audit() {
  open(
    'B·T세포 공간 분리 검정',
    `<p>현재 좌표와 B·T세포 수를 고정하고 세포 유형 표지만 199번 무작위로 바꿉니다. 같은 유형이 이웃할 확률의 차이를 퍼센트포인트로 표시합니다.</p><div class="panel" id="nullPanel">계산 중…</div>
 <p>기준 반경은 45 µm입니다. 30·75 µm에서도 같은 방향인지 확인하세요. 범위는 순열값의 가운데 약 95%입니다. 이 범위는 생체 실험의 신뢰구간과 구별해야 합니다.</p><div id="conditional" class="panel"></div>
 <div class="flex end"><button class="outline" id="nullCSV">검정 CSV</button><button class="primary" id="localMap">이웃 분포 보기</button></div>`,
  )
  const target = id('nullPanel')
  id('nullCSV').disabled = true
  id('localMap').onclick = () => {
    mode(5)
    close()
  }
  setTimeout(() => {
    if (!target.isConnected) return
    const rows = [30, 45, 75].map((radius) => ({
      seed: sim.cfg.seed,
      time: sim.time,
      radius,
      ...measure(sim.cells, sim.scale, radius, 199, sim.cfg.seed + 134),
    }))
    const fmt = (x) => (x == null ? '—' : x.toFixed(2))
    target.innerHTML =
      '<div class="muted">현재 분리도 · 45 µm · ' +
      formatTime(sim.time) +
      '</div><div class="bigVal">' +
      fmt(rows[1].sep) +
      ' %p</div><table><tr><th>반경</th><th>동종 쌍 %</th><th>기대 %</th><th>차이 %p</th><th>순열 범위 %p</th></tr>' +
      rows
        .map(
          (m) =>
            '<tr><td>' +
            m.radius +
            '</td><td>' +
            fmt(m.same) +
            '</td><td>' +
            fmt(m.expected) +
            '</td><td>' +
            fmt(m.sep) +
            '</td><td>' +
            fmt(m.lo) +
            ' ~ ' +
            fmt(m.hi) +
            '</td></tr>',
        )
        .join('') +
      '</table>'
    const { local, intervals } = stratified(sim.cells, sim.scale, sim.cfg.seed + 12481)
    target.insertAdjacentHTML('beforeend', typedComparison([local]))
    id('conditional').innerHTML =
      '<h4>구조별 세포 수를 고정한 대조</h4><p>실질, 피막하동, 림프동, HEV 주변에서 각각 B·T세포 수를 유지합니다. 45 µm 이내 동종 쌍의 조건부 기대치는 ' +
      fmt(local.conditional) +
      '%입니다.</p><div class="bigVal">' +
      fmt(local.sep_cond) +
      ' %p</div><p class="muted">구조별 199회 순열 범위　' +
      fmt(local.lo) +
      ' ~ ' +
      fmt(local.hi) +
      ' %p</p><table><tr><th>거리 구간 µm</th><th>쌍 수</th><th>전체 대조 %p</th><th>구조별 대조 %p</th></tr>' +
      intervals
        .map(
          (r) =>
            '<tr><td>' +
            r.lo_um +
            '–' +
            r.hi_um +
            '</td><td>' +
            num(r.bb + r.tt + r.bt) +
            '</td><td>' +
            fmt(r.sep) +
            '</td><td>' +
            fmt(r.sep_cond) +
            '</td></tr>',
        )
        .join('') +
      '</table><p class="muted">표의 거리 구간은 서로 겹치지 않습니다. 국소 군집의 공간 범위를 확인하세요.</p><button class="outline" id="condCSV">구조별 대조 CSV</button>'
    id('condCSV').onclick = () =>
      saveFile(
        'stratified.csv',
        asCSV(
          [local, ...intervals].map((r) => ({
            seed: sim.cfg.seed,
            time: sim.time,
            ...r,
            ...lineage(r),
            lo: r.lo ?? null,
            hi: r.hi ?? null,
            p: r.p ?? null,
          })),
        ),
      )
    id('nullCSV').disabled = false
    id('nullCSV').onclick = () =>
      saveFile(
        'null.csv',
        asCSV(rows.map((r) => ({ ...r, lo: r.lo ?? null, hi: r.hi ?? null, p: r.p ?? null }))),
      )
  }, 50)
}
id('trace').onclick = audit
id('trace').onkeydown = (e) => {
  if (e.key === 'Enter') audit()
}
init()
mode(7)
inspect()
view.draw(sim)
requestAnimationFrame(frame)
