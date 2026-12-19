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
import {
  Simulation,
  Tracers,
  types,
  colors,
  defaults,
  codes,
  genes,
  signalNames,
  atlas,
  grid,
} from './simulation.js'
import { View, avatar } from './render.js'
import { DT, clamp, zones, H } from './flow.js'
import { parameters, readInput, snapshot, asCSV, formatTime } from './io.js'
import { af, molecule } from './protein.js'
import tissue from '../data/section.png'
import sources from '../data/sources.json' with { type: 'json' }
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
  guide = ['해부 구조', '구역 이름', '유체 흐름', '선택 세포 궤적'],
  fields = ['림프 유속', 'CCL21', 'CXCL13', 'IL-6']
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
const code = (c) => codes[c.t] + '-' + String(c.id + 1).padStart(4, '0')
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
  id('modelDetail').textContent = input ? '사용자 좌표' : cfg.mix ? '혼합 배치' : '가상 3D 모델'
  id('meanLine').innerHTML = ''
}
function record() {
  const c = active()
  const item = {
    time: sim.time,
    id: c.id + 1,
    type: codes[c.t],
    x_um: c.x,
    y_um: c.y,
    z_um: c.z,
    speed_um_min: c.speed * 60,
    region: zones[c.reg],
    CCL21: c.ligand[0],
    CXCL13: c.ligand[1],
    IL6: c.ligand[2],
  }
  c.signal.forEach((v, i) => (item[signalNames[i]] = v))
  c.rna.forEach((v, i) => (item[genes[26 + i]] = v))
  if (view.track.length >= 3600) view.track.shift()
  view.track.push(item)
  view.history.push(c.signal.slice())
  view.trail.push([c.x, c.y, c.z])
  if (view.history.length > 75) view.history.shift()
  if (view.trail.length > 600) view.trail.shift()
}
function advance() {
  sim.step()
  view.tracers.step(sim)
  record()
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
const markerSets = [
  [9, 8, 10, 11, 12],
  [0, 1, 2, 3, 6],
  [14, 11, 21, 12, 13],
  [19, 20, 21, 24, 22],
  [15, 16, 17, 18, 1],
  [22, 23, 24, 25, 13],
  [10, 9, 11, 21, 12],
]
function inspect() {
  const c = active(),
    r = sim.prediction(c)
  id('position').innerHTML =
    row('해부 구역', zones[c.reg]) +
    row(
      '좌표 (x, y, z)',
      `<b class="mono">${[c.x, c.y, c.z].map((x) => x.toFixed(0)).join(', ')}</b> <em>µm</em>`,
    ) +
    row('이동 속도', `<b class="mono">${(c.speed * 60).toFixed(2)}</b> <em>µm/min</em>`) +
    row('국소 유속', `<b class="mono">${sim.hyd.speed[c.idx].toFixed(3)}</b> <em>µm/s</em>`)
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
  id('rna').innerHTML = markerSets[c.t]
    .map(
      (i) =>
        `<button data-g="${i}" title="3D 지도에 표시"><span>${genes[i]}</span><div class="bar"><b style="width:${clamp(r.mean[i] / 5.8) * 100}%"></b></div><span class="mono">${r.mean[i].toFixed(2)}</span></button>`,
    )
    .join('')
  id('time').textContent = formatTime(sim.time)
  const h = sim.history.slice(-100).map((s) => s.erk)
  id('meanLine').innerHTML = spark(h, '#50e2ce', 220, 0.02)
  id('mean').textContent = h.at(-1).toFixed(3)
  if (id('scaleHi')) id('scaleHi').textContent = limits()[1]
}
id('rna').onclick = (e) => {
  const b = e.target.closest('button')
  if (b) mode(3, +b.dataset.g)
}
id('signals').onclick = (e) => {
  const b = e.target.closest('button')
  if (b) mode(2, +b.dataset.s)
}
function limits() {
  const i = view.channel
  if (view.mode === 1)
    return ['0', i ? Math.max(...sim.c[i - 1]).toFixed(2) + ' nM' : sim.hyd.max.toFixed(2) + ' µm/s']
  if (view.mode === 2 || i >= 26) return ['0', '0.85+']
  const [, , m, d] = atlas.model.norm
  return [Math.max(0, m[i] - 1.8 * d[i]).toFixed(2), (m[i] + 1.8 * d[i]).toFixed(2) + ' log1p']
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
  const arr = [null, fields, signalNames, genes][n],
    lim = limits()
  key.innerHTML = `<select aria-label="시각화 대상">${arr.map((s, j) => '<option value="' + j + '" ' + (j === i ? 'selected' : '') + '>' + s + (n === 3 && j >= 26 ? ' · 반응' : '') + '</option>').join('')}</select><div class="ramp" ${n === 1 ? 'style="background:linear-gradient(90deg,transparent,' + ['#31c4e3', '#b892ff', '#ffab5e', '#30d9ed'][i] + ')"' : ''}></div><div class="row mono"><span>${lim[0]}</span><span id="scaleHi">${lim[1]}</span></div>`
  if (n === 1 && i > 0)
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
    while (acc >= DT && performance.now() - start < 33) {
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
  `유입 ${(sim.hyd.influx / 1e3).toFixed(2)} pL/s · 유출 ${(sim.hyd.outflux / 1e3).toFixed(2)} pL/s · 최대 발산 오차 ${sim.hyd.err.toExponential(1)} s⁻¹`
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
    `<form id="lookup"><p>세포 ID 뒤의 숫자를 입력하세요. 1 ~ ${num(sim.cells.length)}</p><div class="flex"><input id="lookupId" required type="number" min="1" max="${sim.cells.length}" value="${view.selected + 1}"><button class="primary">선택하고 확대</button></div></form>`,
  )
  id('lookup').onsubmit = (e) => {
    e.preventDefault()
    select(+id('lookupId').value - 1)
    center()
    close()
  }
}
id('advanced').onclick = () => {
  open(
    '고급 설정',
    `<div class="group" id="more"></div><p class="muted" id="hyd">${hydText()}</p><hr><h4>초기 조건</h4><p>아래 설정은 새 실행을 시작할 때 적용됩니다. 혼합 배치는 기질·내피세포를 고정하고 다른 세포의 위치를 서로 섞습니다.</p><form id="newrun" class="group"><div class="flex between"><label>난수 시드　<input required id="seed" type="number" min="1" max="4294967295" value="${sim.cfg.seed}"></label><label>세포 수　<input required id="countN" type="number" min="100" max="10000" value="${sim.cells.length}" ${custom ? 'disabled' : ''}></label></div>
  <label><input type="checkbox" id="mix" ${sim.cfg.mix ? 'checked' : ''} ${custom ? 'disabled' : ''}> 혼합 배치로 시작</label>${custom ? '<p>가져온 좌표가 적용되어 있습니다. <button id="clearCustom" type="button" class="outline">기본 모델 복원</button></p>' : ''}<div class="flex end"><button class="outline" type="button" id="back">현재 실행 유지</button><button class="primary">새 실행 시작</button></div></form>`,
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
    init({ ...sim.cfg, seed: +id('seed').value, n: +id('countN').value, mix: id('mix').checked }, custom)
    close()
  }
}
import { paired, met, summary } from './experiment.js'
import sampleText from '../example/paired.csv' with { type: 'text' }
import sampleSettings from '../example/paired.json' with { type: 'json' }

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
  <button class="textBtn" id="snap">${icon('FileText')}세포별 위치 · 신호 · 발현 CSV ${icon('Download')}</button>
  <button class="textBtn" id="gridCSV">${icon('Waves')}격자별 압력 · 유속 · 농도 CSV ${icon('Download')}</button>
  <button class="textBtn" id="track">${icon('LocateFixed')}선택 세포 궤적 및 신호 CSV ${icon('Download')}</button>
  <button class="textBtn" id="hist">${icon('ChartNoAxesCombined')}집단 지표 시계열 CSV ${icon('Download')}</button>
  <button class="textBtn" id="json">${icon('Settings2')}실행 설정 및 변경 이력 JSON ${icon('Download')}</button>
  <button class="textBtn" id="png">${icon('Image')}3D 화면 PNG ${icon('Download')}</button>
  <p class="muted">CSV의 local_log1p는 주변 조직의 추정값이고 response는 가상 세포의 반응 지수입니다. 집단 지표는 10초 간격이며 선택 세포 기록은 선택 이후 최근 2시간 이내입니다. JSON을 다시 열면 현재 설정으로 0초부터 시작합니다. 이전 상태는 소스에 포함된 재생 스크립트로 복원할 수 있습니다.</p>`,
  )
  const base = 'LN-' + sim.cfg.seed + '-' + sim.time + 's-'
  id('snap').onclick = () => saveFile(base + 'cells.csv', snapshot(sim))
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
            region: zones[grid.zone[i]],
            port: grid.port[i],
            p_mPa: h.P[i],
            ux_um_s: h.v[0][i],
            uy_um_s: h.v[1][i],
            uz_um_s: h.v[2][i],
            CCL21_nM: sim.c[0][i],
            bound_CCL21_nM: sim.bound[i],
            CXCL13_nM: sim.c[1][i],
            IL6_nM: sim.c[2][i],
            cells: sim.total[i],
          }
        }),
      ),
    )
  id('track').onclick = () => saveFile(base + 'track.csv', asCSV(view.track))
  id('hist').onclick = () => saveFile(base + 'history.csv', asCSV(sim.history))
  id('json').onclick = () =>
    saveJson(base + 'config.json', {
      version: 1,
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
    const item = ['세포 유형', fields[view.channel], signalNames[view.channel], genes[view.channel]][
      view.mode
    ]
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
id('allGene').onclick = () => {
  const c = active(),
    r = sim.prediction(c)
  open(
    '유전자 발현 추정 · ' + code(c),
    `<h4>신호에 따른 세포 반응</h4><p>ERK, AKT, STAT3, NF-κB 신호를 시간에 걸쳐 적분한 가설적 반응 지수입니다. 0~1 범위이며 RNA 계수로 보정되지 않았습니다.</p>
  <div class="grid2">${c.rna.map((x, i) => `<button class="outline" data-g="${i + 26}">${genes[i + 26]}　<strong class="mono">${x.toFixed(3)}</strong> ${icon('ArrowUpRight', 14)}</button>`).join('')}</div>
  <hr><h4>국소 조직의 표지 유전자</h4><p>선택한 세포 주변의 세포 조성에서 구역 평균을 추정합니다. 같은 격자의 세포는 값을 공유합니다. ±는 신경망 4개의 표준편차입니다. 공간 검증 R²는 같은 절편의 구역 평균에 대한 값입니다. 유전자를 누르면 3D 지도로 돌아갑니다.</p>
  <table><tr><th>유전자</th><th>log1p</th><th>± SD</th><th>공간 검증 R²</th></tr>${atlas.genes.map((g, i) => `<tr><td><button class="accent" data-g="${i}">${g} ${icon('ArrowUpRight', 13)}</button></td><td>${r.mean[i].toFixed(3)}</td><td>${r.sd[i].toFixed(3)}</td><td>${atlas.test.r2[i].toFixed(3)}</td></tr>`).join('')}</table>`,
  )
  $$('#body [data-g]').forEach(
    (b) =>
      (b.onclick = () => {
        mode(3, +b.dataset.g)
        close()
      }),
  )
}
id('sigInfo').onclick = () => {
  const c = active()
  open(
    '국소 환경과 신호 · ' + code(c),
    `<div class="group"><div class="panel"><h4>세포 주변 농도 · 모델 단위 nM</h4>${c.ligand.map((a, k) => row(fields[k + 1], a.toFixed(4))).join('')}</div>
  <div class="panel"><h4>수용체 및 세포 내 상대 활성</h4>${[...c.recept, ...c.signal].map((a, k) => row(['CCR7', 'CXCR5', ...signalNames][k], a.toFixed(4))).join('')}</div></div>
  <p>CCL21–CCR7과 CXCL13–CXCR5 점유율, 접촉과 압박이 ERK·AKT 등에 반영됩니다. IL-6은 STAT3로 연결됩니다. T세포의 LCK 항은 항원 특이성을 모르는 상태에서 접촉을 대리 변수로 씁니다.</p><p class="muted">신호 그래프는 선택 이후 최근 150초 이내를 자동 축척합니다. 활성은 무차원 0~1이며 실측 인산화율과 다릅니다. 수용체 발현과 반응 시간은 가정값입니다.</p><button id="protLink" class="outline">단백질 구조 보기</button>`,
  )
  id('protLink').onclick = () => protein(0)
}
function protein(i) {
  const a = af[i],
    c = active(),
    p = a.confidence.reduce((x, y) => x + y) / a.xyz.length
  open(
    'AlphaFold · 단백질 구조',
    `<div class="flex between"><select id="which">${options(
      af.map((s) => s.name + ' · ' + s.uid),
      i,
    )}</select><button id="molPlay" class="outline">동역학 정지</button></div>
  <p>선택 세포 ${code(c)} · ${a.name} 관련 경로의 상대 활성 <strong>${c.signal[[0, 1, 4][i]].toFixed(3)}</strong></p>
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
function data(k = 0) {
  const labels = ['공간 아틀라스', '모델과 한계', '자료 불러오기', '출처']
  open(
    '데이터 및 모델',
    `<div class="dlgTabs">${labels.map((v, i) => `<button class="${k === i ? 'active' : ''}">${v}</button>`).join('')}</div><div id="detail"></div>`,
    true,
    'data',
  )
  $$('.dlgTabs button').forEach((b, i) => (b.onclick = () => data(i)))
  const el = id('detail')
  if (k === 0) {
    el.innerHTML = `<div class="grid2"><div><canvas id="tissue" width="600" height="600"></canvas><div class="flex between" style="margin-top:12px"><select id="layer">${options(['세포 유형별 비율', '유전자 구역 평균', '조직 이미지'])}</select><select id="what"></select></div><p class="note">관찰한 2D 절편 · H&amp;E 및 공간 전사체 분석 결과</p></div>
    <div><h4>10x Visium · 사람 림프절</h4><p>일치하는 3,991개 지점 중 하나를 클릭하세요. 처음에는 선택 위치의 가상 구역과 연결된 참조 지점을 표시합니다. 가상 세포와 실제 세포의 일대일 대응은 없습니다.</p>
    <div id="spot" class="panel"></div><p id="scale" class="muted"></p></div></div>`
    const can = id('tissue'),
      ctx = can.getContext('2d'),
      im = new window.Image(),
      layer = id('layer'),
      what = id('what')
    let a = active().spot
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
        (mode === 1 ? ' · ' + genes[g] + ' ' + val(s).toFixed(2) + ' log1p' : '') +
        '</p>' +
        types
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
      what.innerHTML = options(layer.value === '0' ? types : atlas.genes)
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
  } else if (k === 1) {
    el.innerHTML = `<div class="grid2">
    <div class="panel"><h4>01　해부 구조와 공간</h4><p>길이 700 µm의 축소 모형입니다. 피막하동, 소포, 배중심, 부피질과 수질을 수학적 경계로 정했습니다. 절편의 10개 클러스터를 구역별로 표본 추출해 7개 세포군을 배치합니다. 실제 환자의 3D 재구성이 아닙니다.</p><p>혈관과 섬유의 모양은 개념도입니다. 회전하면 보이는 세포의 크기와 밝기가 달라집니다.</p></div>
    <div class="panel"><h4>02　유체와 확률적 이동</h4><p>격자 ${grid.active.length}개 · 간격 32 µm · Δt 2초. 정상 Stokes–Brinkman 압력 해와 이류·확산·반응을 연결합니다. 세포는 흐름, 지속 운동, 열 잡음, 접촉, 점착과 농도 기울기에 반응합니다.</p><p>기질은 고정하고 림프구 유입과 유출은 생략했습니다. 저항과 투과도에 쓰는 값은 예시입니다.</p><p class="muted">${hydText()}</p></div>
    <div class="panel"><h4>03　세포 내 신호</h4><p>CCL21, CXCL13, IL-6과 접촉력이 신호 및 전사 반응에 영향을 줍니다. 신호는 이동 방향과 분비량에 다시 반영됩니다. 분자 보기에서 키나아제 3종의 Cα 모형을 별도로 계산합니다.</p><button class="outline" id="protData">구조 보기</button></div>
    <div class="panel"><h4>04　유전자 발현 추정</h4><p>신경망 4개가 이웃의 세포 조성으로부터 표지 유전자 26개의 구역 평균을 추정합니다. 같은 절편의 공간 블록 ${atlas.test.n}개 지점에서 MAE ${atlas.test.mae}, 학습 평균만 사용한 기준값 ${atlas.test.meanBaseline}입니다.</p><p>군집을 만든 절편을 공유하므로 검증에 정보가 섞일 수 있습니다. 다른 공여자나 단일세포 시계열 예측력은 미확인입니다.</p></div></div><p class="muted">가설 탐색용입니다. 성장과 분화, 세포 생사, 항원 인식, 원자 수준 용매 및 환자별 보정은 포함하지 않습니다.</p>`
    id('protData').onclick = () => protein(0)
  } else if (k === 2) {
    el.innerHTML = `<h4>초기 세포 좌표 CSV 또는 실행 설정 JSON</h4><p>파일은 브라우저에서만 읽습니다. 유효한 파일을 적용하면 현재 실행이 초기화됩니다. 보존하려면 먼저 결과를 내보내세요.</p>
    <div class="panel"><code>type,x_um,y_um,z_um<br>T,-52,35,60<br>B,64,-138,12</code><p>좌표는 모델 중심 기준 µm 단위입니다. 세포 유형은 ${codes.join(', ')} 중 하나입니다. 쉼표로 구분한 최대 10,000개 행을 받습니다. 내보낸 세포 CSV도 좌표 입력으로 사용할 수 있습니다.</p></div>
    <p>현재 버전은 원본 H5AD 또는 FASTQ를 브라우저에서 직접 읽지 않습니다. 원본 공간 자료를 변경할 때는 소스의 학습 스크립트를 사용합니다.</p>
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
          cfg.mix = false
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
  } else {
    const link = (url, s) => '<a rel="noreferrer" target="_blank" href="' + url + '">' + s + ' ↗</a>'
    el.innerHTML = `<h4>공간 데이터와 학습 표적</h4><p>10x Genomics · V1_Human_Lymph_Node, CC BY 4.0. 공개 절편을 재분석한 아래 자료를 바코드 기준으로 결합했습니다.</p>
    <p>${link(sources['cells.csv'].url, 'Aida Khaleghi · 세포군별 cell2location 추정치')}<br>${link(sources['genes.csv'].url, 'qkrvlfg123 · 구역별 표지 유전자 평균')} · ${link(sources['labels.csv'].url, '군집 라벨')}<br>${link(sources['lymph.csv'].url, 'Qasim Hussain · 절편 좌표')} · ${link(sources['he.png'].url, 'H&E 이미지')}</p>
    <p>${link('https://doi.org/10.1038/s41587-021-01139-4', 'Kleshchevnikov et al. · Cell2location')}<br>통합 림프기관 단일세포 참조를 사용한 재분석 결과에 기반합니다.</p>
    <hr><h4>단백질과 물리 모델</h4><p>${link('https://doi.org/10.1038/s41586-021-03819-2', 'Jumper et al. · AlphaFold')}<br>AlphaFold DB · DeepMind Technologies Limited · CC BY 4.0. Cα 좌표를 중심에 맞춰 변환했습니다. ${af.map((a) => link(sources[a.uid + '.cif'].url, a.name)).join(' · ')}</p>
    <p>${link('https://pubmed.ncbi.nlm.nih.gov/?term=Jafarnejad+Modeling+lymph+flow+and+fluid+exchange', 'Jafarnejad et al. · 림프절 유체 모델 관련 문헌')}</p><p class="muted">원본 위치와 파일 해시는 소스의 data/sources.json에 수록했습니다. 3D 형상, 속도, 전달 계수 및 신호 강도는 별도로 가정했습니다.</p>`
  }
}
id('info').onclick = () =>
  open(
    '시뮬레이터 사용 안내',
    `<h4>1　조직 내부 탐색</h4><p>드래그로 회전하고 휠로 확대합니다. Shift를 누르고 드래그하면 화면이 이동합니다. 표시 레이어 옆 설정에서 깊이 단면을 조절하세요. 유체·농도에서 물질을 선택하면 브라운 운동과 유속에 따라 이동하는 흰 추적 입자가 나타납니다.</p>
<h4>2　세포 하나 추적</h4><p>세포를 클릭한 뒤 분석 창의 조준 아이콘을 누르면 확대됩니다. 궤적을 켜고 세포 내 신호나 유전자 이름을 누르면 지도를 볼 수 있습니다. 선택이 바뀌면 추적 기록이 다시 시작됩니다.</p>
<h4>3　물리 조건 비교</h4><p>일시 정지 후 2초씩 진행하거나 배속을 바꿔 관찰하세요. 실제 속도는 CPU에 따라 달라집니다. 실험 비교에서 혼합 배치로 시작하고 주화성을 꺼서 세포 분포 변화를 확인해 보세요.</p>
<p class="muted">상태는 이 창의 메모리에만 남습니다. 내보내기로 저장하세요. 의학적 판단에 사용할 수 없는 가설 탐색용 축소 모형입니다.</p><button class="outline" id="modelHelp">모델과 한계 보기</button>`,
  )
document.addEventListener('click', (e) => {
  if (e.target.id === 'modelHelp') data(1)
})
import pressureText from '../example/pressure/paired.csv' with { type: 'text' }
import pressureSettings from '../example/pressure/paired.json' with { type: 'json' }
const cols = sampleText.split('\n')[0].split(',')
const rowsFrom = (text) =>
  text
    .trim()
    .split('\n')
    .slice(1)
    .map((l) => Object.fromEntries(l.split(',').map((v, i) => [cols[i], isNaN(+v) ? v : +v])))
const samples = [
  { settings: sampleSettings, rows: rowsFrom(sampleText), label: '주화성 예시' },
  { settings: pressureSettings, rows: rowsFrom(pressureText), label: '압력 예시' },
]
let last = samples[0],
  latest = null
function comparison() {
  open(
    '실험 비교',
    `<p style="margin-top:0">같은 초기 좌표와 난수로 두 조건을 0초부터 실행합니다. A에는 현재 설정을 사용하고 B에서는 변수 하나만 바꿉니다. 진행 중인 3D 모델의 상태는 보존됩니다.</p>
  <div class="panel"><div class="grid2"><div class="group"><div class="flex between"><select id="variable">${options(
    keys.map((k) => parameters[k][0]),
    5,
  )}</select><span id="condA"></span></div><div id="condB"></div></div>
  <div class="group"><div class="flex"><select id="duration" aria-label="실험 시간"><option value="60">1분</option><option value="300" selected>5분</option><option value="600">10분</option></select><select id="rep" aria-label="반복 횟수"><option value="1">시드 1개</option><option value="3" selected>시드 3개</option><option value="5">시드 5개</option></select><label><input type="checkbox" id="random" ${custom ? 'disabled' : 'checked'}> 혼합 배치</label></div>
  <button class="primary" id="pairRun">${icon('Play', 15)} 비교 실행</button></div></div>
  <progress id="progress" value="0" max="1" hidden></progress><div class="error" id="expErr"></div></div>
  <div class="flex between" style="margin:18px 0 12px"><div class="flex"><select id="preset" aria-label="표시할 결과"><option value="0">주화성 예시</option><option value="1">압력 예시</option><option value="2" disabled>최근 실행</option></select><span class="muted" id="resultLabel"></span></div><select id="metric">${options(Object.values(met))}</select></div>
  <div class="panel" id="results"></div>
  <div class="flex end"><button class="outline" id="pairSetup">실험 설정 JSON</button><button class="outline" id="pairCSV">${icon('Download')}비교 결과 CSV</button></div>
  <p class="muted">소포와 기본 분비 위치는 모형에 미리 지정되어 있습니다. 각 조건의 농도장과 신호를 먼저 초기화합니다. 혼합 배치의 변화는 주어진 환경에서 공간 분리가 나타나는지를 보여 줍니다. 시드 간 차이는 모형 내 변동성입니다.</p>`,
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
      unit = k === 'b' || k === 't' ? '%p' : '',
      digits = k === 'b' || k === 't' || k === 'msd' || k === 'pairs' ? 2 : 4
    const fmt = (x) => (x == null ? '—' : x.toFixed(digits))
    id('preset').options[2].disabled = !latest
    id('preset').value = latest === last ? '2' : String(samples.indexOf(last))
    id('resultLabel').textContent =
      s.seconds / 60 +
      '분 · 시드 ' +
      s.count +
      '개 · ' +
      (s.initialCells ? '사용자 좌표' : s.config.mix ? '혼합 배치' : '아틀라스 배치')
    const r = id('results')
    if (diff === null) {
      r.textContent = '이 지표에 해당하는 세포가 없습니다.'
      return
    }
    const span = Math.max(0.001, Math.max(...all) - Math.min(...all)),
      lo = Math.max(0, Math.min(...all) - 0.15 * span),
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
  id('pairSetup').onclick = () => saveJson('paired.json', last.settings)
  id('pairRun').onclick = async () => {
    if (busy) {
      stop = true
      return
    }
    const key = keys[+id('variable').value],
      value = +id('r_trial').value,
      config = { ...sim.cfg, mix: id('random').checked },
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
    controls.forEach((c) => (c.disabled = c.id === 'random' && !!custom))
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
init()
inspect()
view.draw(sim)
requestAnimationFrame(frame)
