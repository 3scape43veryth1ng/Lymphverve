import { volumeView, nearFrc } from './volume.js'
import { $, save, pct, toast } from '../atlas/utils.js'
import { csv } from '../atlas/data.js'
import { accessible } from './mask.js'
const colors = ['#ffbf74', '#56ebd4']
const labels = {
  base: '기본',
  staticFlow: '압력 차 0',
  weakFeedback: '기질 피드백 0.75×',
  noTaxis: '화학주성 0',
  locked: '기질 · 피막 고정',
  guidance: '섬유 유도 0',
  rewire301: '연결 교환 301',
  rewire302: '연결 교환 302',
}
async function read(id) {
  const src = document.getElementById(id)
  if (!src) throw Error('기록을 찾지 못했습니다.')
  const buf = Uint8Array.from(atob(src.textContent), (v) => v.charCodeAt(0))
  return new Response(new Blob([buf]).stream().pipeThrough(new DecompressionStream('gzip')))
}
const option = (v, k = v) => '<option value="' + v + '">' + k + '</option>'
const endpoint = (r) => r.series.find((e) => e.t === 360)
const step = 34,
  px = (a) => 480 + (a[1] / 12) * step,
  py = (a) => 285 - (a[0] / 12) * step
const ink = (v, strong) => {
  const a = v > 0.5 ? [83, 79, 133] : [19, 182, 181],
    b = v > 0.5 ? [192, 144, 255] : [83, 79, 133],
    f = v > 0.5 ? 2 * v - 1 : 2 * v
  const p = a.map((n, j) => Math.round((n + (b[j] - n) * f) * (strong ? 1 : 0.82)))
  return 'rgb(' + p.join(',') + ')'
}
export async function studyPane(launch) {
  if (!$('factors')) return
  try {
    const { runs, xyz } = await (await read('series9')).json()
    const allow = xyz.map((a) => accessible(...a))
    const byId = new Map(runs.map((v) => [v.id, v]))
    let r,
      k = 0,
      snap = 0,
      flag = 0,
      grid,
      mark = xyz.findIndex((v) => String(v) === '48,0,36')
    let view3D = false
    const camera = volumeView(
      xyz,
      allow,
      () => showSlice(),
      (i) => {
        mark = i
        $('z9').value = xyz[i][2]
        showSlice()
      },
    )
    const nav = $('timebar9')
    const threshold = () => parseInt($('cut9').value) / 100
    const group = () => $('cohort9').value
    const activePlane = () => +$('z9').value
    const where = (a) => a.join(', ') + ' µm'
    const skip = (i) => i < 0 || xyz[i][2] !== activePlane()
    function describe() {
      const coords = xyz[mark]
      const [n, f, links] = nearFrc(coords, r.net.nodes[+nav.value], r.net.edges)
      $('local9').textContent = 'FRC ' + n + '개 · FDC 유사 ' + f + '개 · 섬유 ' + links + '개'
      const b = grid[mark * 2],
        t = grid[mark * 2 + 1]
      $('where9').textContent = where(coords)
      $('read9').innerHTML =
        '<div class="readFigure"><strong>' +
        (b + t ? pct(b / (b + t)) : '–') +
        '</strong><span>B ' +
        b +
        '　T ' +
        t +
        '</span></div>' +
        '<div class="mini9"><b style="width:' +
        (100 * b) / (b + t || 1) +
        '%"></b></div><em>' +
        (!allow[mark]
          ? '실질 관측 범위 밖'
          : b < 50
            ? 'B세포 50개 미만'
            : b / (b + t) >= threshold()
              ? '두 지도에서 기준 충족'
              : '두 지도에서 비율 미달') +
        '</em>'
    }
    function paint(j) {
      const c = $('canvas9' + j).getContext('2d'),
        z = activePlane()
      c.clearRect(0, 0, 960, 570)
      if (view3D)
        camera.paint(
          c,
          j,
          grid,
          mark,
          threshold(),
          r.net.nodes[+nav.value],
          r.net.edges,
          $('frc9').checked,
          ink,
        )
      else {
        c.lineWidth = 1
        c.strokeStyle = '#132336'
        c.beginPath()
        for (let u = -14; u <= 14; u++) {
          c.moveTo(480 + step * u, 15)
          c.lineTo(480 + step * u, 555)
          c.moveTo(20, 285 + step * u)
          c.lineTo(940, 285 + step * u)
        }
        c.stroke()
        for (const [i, p] of xyz.entries()) {
          if (p[2] !== z) continue
          const x = px(p),
            y = py(p)
          if (j && !allow[i]) {
            c.fillStyle = '#5a7490'
            c.fillRect(x - 2, y - 2, 4, 4)
            continue
          }
          const b = grid[2 * i],
            t = grid[2 * i + 1],
            v = b / (b + t || 1),
            ok = b >= 50 && v >= threshold()
          c.fillStyle = b < 50 ? '#203649' : ink(v, ok)
          c.beginPath()
          c.roundRect(x - 16, y - 16, 32, 32, 4)
          c.fill()
          if (ok) {
            c.lineWidth = 2.1
            c.strokeStyle = '#f2edffba'
            c.stroke()
          }
        }
        c.strokeStyle = '#ffd173'
        c.lineWidth = 5
        c.beginPath()
        c.arc(px(xyz[mark]), py(xyz[mark]), 21, 0, 2 * Math.PI)
        c.stroke()
        c.font = '21px Plex,monospace'
        c.fillStyle = '#9aafc6'
        c.fillText('Y →', 865, 538)
        c.fillText('X ↑', 40, 46)
        c.fillStyle = '#afc5da'
        c.fillRect(41, 516, step * 4, 3)
        c.fillText('48 µm', 41, 545)
      }
      const a = snap[j ? 'tissue' : 'original'][k]
      $('stats9' + j).innerHTML = ['3D 밀집 영역', 'FDC 동반 쌍', '연속 시간']
        .map(
          (n, i) =>
            '<span>' +
            n +
            '<b>' +
            [a[0] + '곳', a[2] + '쌍', a[3] == null ? '보조 관측' : a[3] + '분'][i] +
            '</b></span>',
        )
        .join('')
    }
    // Load only the active trial and its requested matched counterfactual.
    function hydrate(a) {
      if (!a.ready)
        a.ready = (async () => {
          const bin = await (await read('layer9-' + a.id)).arrayBuffer()
          a.net = await (await read('net9-' + a.id)).json()
          a.layer = new Uint16Array(bin)
        })()
      return a.ready
    }
    let pairToken = 0
    const pairPanel = $('paired9')
    const name9 = { F: 'FRC 망', P: '세포 배치', M: '운동' }
    async function pairedMaps() {
      const ticket = ++pairToken
      pairPanel.hidden = group() !== 'fixed'
      if (!r || !pairPanel.open || pairPanel.hidden) return
      const factor = $('pairFactor9').value
      const arms = [301, 302].map((seed) =>
        byId.get(
          ['fixed', ...['F', 'P', 'M'].map((f) => (f === factor ? seed : r[f])), 'base'].join('-'),
        ),
      )
      if (arms.some((a) => !a)) return
      const j = $('pairView9').value
      await Promise.all(arms.map(hydrate))
      if (ticket !== pairToken) return
      const frame = arms.map((a) => a.series.findIndex((b) => b.t === snap.t))
      if (frame.includes(-1)) return
      const fixed = Object.keys(name9)
        .filter((v) => v !== factor)
        .map((v) => name9[v] + ' ' + r[v])
        .join(' · ')
      $('hold9').textContent = fixed + ' 고정　/　' + snap.t + '분　/　Z = ' + activePlane() + ' µm'
      const durations = []
      for (const [m, a] of arms.entries()) {
        const at = frame[m]
        const values = a.series[at][j][k]
        durations.push(values[3])
        const u = a.layer.subarray(at * xyz.length * 2, (at + 1) * xyz.length * 2)
        const ctx = $('abmap9' + m).getContext('2d')
        ctx.clearRect(0, 0, 960, 570)
        for (const [p, q] of xyz.entries()) {
          if (q[2] !== activePlane()) continue
          const x = px(q),
            y = py(q)
          if (!allow[p] && j === 'tissue') {
            ctx.fillStyle = '#4a657d'
            ctx.fillRect(x - 2, y - 2, 4, 4)
            continue
          }
          const b = u[2 * p],
            t = u[2 * p + 1],
            share = b / (b + t || 1)
          const ok = b >= 50 && share >= threshold()
          ctx.fillStyle = b < 50 ? '#203649' : ink(share, ok)
          ctx.beginPath()
          ctx.roundRect(x - 16, y - 16, 32, 32, 4)
          ctx.fill()
          if (ok) {
            ctx.lineWidth = 2
            ctx.strokeStyle = '#dfe4f9'
            ctx.stroke()
          }
        }
        const nodes = a.net.nodes[at]
        if ($('abFrc9').checked) {
          // Thin slab for drawing only. The numerical assay always uses full 3D counts.
          const near = (p) => Math.abs(p[2] - activePlane()) <= 12
          ctx.lineWidth = 1.9
          ctx.strokeStyle = '#72e7d58c'
          for (const [tail, head] of a.net.edges) {
            const p = nodes[tail],
              q = nodes[head]
            if (!near(p) || !near(q)) continue
            ctx.beginPath()
            ctx.moveTo(px(p), py(p))
            ctx.lineTo(px(q), py(q))
            ctx.stroke()
          }
          for (const p of nodes)
            if (near(p)) {
              ctx.fillStyle = p[3] >= 0.5 ? '#ffc06a' : '#60eed7'
              ctx.beginPath()
              ctx.arc(px(p), py(p), 6.3, 0, 2 * Math.PI)
              ctx.fill()
            }
        }
        ctx.lineWidth = 4
        ctx.strokeStyle = '#ffd576'
        ctx.beginPath()
        ctx.arc(px(xyz[mark]), py(xyz[mark]), 21, 0, Math.PI * 2)
        ctx.stroke()
        const b = u[2 * mark],
          t = u[2 * mark + 1]
        const [n, fdc, links] = nearFrc(xyz[mark], nodes, a.net.edges)
        $('abtitle9' + m).textContent = name9[factor] + ' ' + a[factor]
        $('abstat9' + m).textContent = values[0] + '곳 · ' + values[2] + '쌍 · ' + values[3] + '분'
        $('abpoint9' + m).textContent =
          'B ' +
          b +
          '　T ' +
          t +
          '　' +
          (b + t ? pct(b / (b + t)) : '–') +
          '　/　FRC ' +
          n +
          '　FDC 유사 ' +
          fdc +
          '　섬유 ' +
          links
      }
      const delta = durations[1] - durations[0]
      $('abdiff9').textContent =
        '연속 시간 차이 (302 − 301)　' +
        (delta > 0 ? '+' : '') +
        delta +
        '분　·　선택한 지점 (' +
        where(xyz[mark]) +
        ')' +
        (j === 'tissue' && !allow[mark] ? '은 실질 관측 범위 밖입니다.' : '')
    }
    for (const h of ['pairFactor9', 'pairView9', 'abFrc9']) $(h).onchange = pairedMaps
    pairPanel.ontoggle = pairedMaps
    for (const m of [0, 1]) {
      const c = $('abmap9' + m)
      c.onclick = (e) => {
        const r = c.getBoundingClientRect(),
          x = ((e.clientX - r.left) * 960) / r.width,
          y = ((e.clientY - r.top) * 570) / r.height
        const hit = xyz.findIndex(
          (q) => q[2] === activePlane() && Math.abs(px(q) - x) <= 17 && Math.abs(py(q) - y) <= 17,
        )
        if (hit >= 0) {
          mark = hit
          showSlice()
        }
      }
    }

    const showSlice = () => {
      if (!grid) return
      if (skip(mark))
        mark = xyz.reduce(
          (best, v, i) =>
            v[2] !== activePlane()
              ? best
              : best < 0 ||
                  Math.hypot(v[0] - xyz[mark][0], v[1] - xyz[mark][1]) <
                    Math.hypot(xyz[best][0] - xyz[mark][0], xyz[best][1] - xyz[mark][1])
                ? i
                : best,
          -1,
        )
      $('zval9').textContent = activePlane() + ' µm'
      paint(0)
      paint(1)
      describe()
      pairedMaps()
    }
    function plot() {
      const chart = $('chart9')
      const bounds = chart.getBoundingClientRect()
      const W = Math.max(340, Math.round(bounds.width || 1000))
      chart.setAttribute('viewBox', '0 0 ' + W + ' 137')
      const X = (t) => 46 + ((W - 64) * t) / r.duration,
        Y = (v) => 115 - v * 100
      let html = ''
      for (const v of [0, 0.5, 1]) {
        html +=
          '<text x="2" y="' +
          (Y(v) + 4) +
          '">' +
          v * 100 +
          '%</text><path stroke="#304255" d="M46 ' +
          Y(v) +
          'H' +
          (W - 18) +
          '"/>'
      }
      for (let t = 0; t <= r.duration; t += W > 660 ? 60 : 120)
        html += '<text x="' + (X(t) - 7) + '" y="134">' + t + '</text>'
      html +=
        '<path stroke="#cab9fc" stroke-width="1.5" stroke-dasharray="5,4" d="M46 ' +
        Y(threshold()) +
        'H' +
        (W - 18) +
        '"/>'
      for (let j = 0; j < 2; j++) {
        let d = '',
          next = true
        for (const v of r.series) {
          if (v.saddle[j] == null) {
            next = true
            continue
          }
          d += (next ? 'M' : 'L') + X(v.t) + ' ' + Y(v.saddle[j])
          next = false
        }
        html +=
          '<path stroke="' +
          colors[j] +
          '" stroke-linejoin="round" stroke-width="2.6" fill="none" d="' +
          d +
          '"/>'
        if (snap.saddle[j] != null)
          html +=
            '<circle cx="' +
            X(snap.t) +
            '" cy="' +
            Y(snap.saddle[j]) +
            '" r="4.7" fill="' +
            colors[j] +
            '"/>'
      }
      html += '<path stroke="#ffffff86" stroke-width="1.5" d="M' + X(snap.t) + ' 5V115"/>'
      chart.innerHTML = html
    }
    function audit() {
      const gates = {
        paired: 'FDC 동반 쌍 존재',
        tooFewRegions: '밀집 영역 2개 미만',
        candidateFilter: '후보 기준 미달',
        noFDCpair: 'FDC 동반 부족',
        giant: '한 영역이 80% 이상 점유',
        overlap: '후보 반경 겹침',
      }
      const reasons = {
        size: '크기',
        shape: '형상',
        cells: '세포 수',
        coreShare: '내부 B 비율',
        contrast: '주변 대비',
      }
      const labels = ['전체', '실질']
      const views = ['original', 'tissue']
      const status = snap.audit.map((a) => a[k])
      $('reason9').textContent =
        snap.t +
        '분 판정 근거　·　' +
        status.map(([gate], j) => labels[j] + ' ' + gates[gate]).join('　/　')
      const earlier = r.series.filter((v) => v.t <= snap.t && v.t % 10 === 0)
      $('audit9').innerHTML = status
        .map(([gate, regs], j) => {
          const record = earlier.find((v) => v[views[j]][k][2] > 0)
          const loss = record && earlier.findLast((v) => v.t > record.t && !v[views[j]][k][2])
          const data = regs
            .map(([n, inside, delta, fdc, fail]) => {
              const desc = fail
                ? fail
                    .split(' ')
                    .map((f) => reasons[f])
                    .join(', ')
                : fdc
                  ? '충족'
                  : 'FDC 없음'
              return (
                '<tr><td>' +
                n +
                '</td><td>' +
                pct(inside) +
                '</td><td>' +
                (100 * delta).toFixed(1) +
                '</td><td>' +
                fdc +
                '</td><td class="' +
                (fail || !fdc ? 'low9' : 'pass9') +
                '">' +
                desc +
                '</td></tr>'
              )
            })
            .join('')
          const jump = (v, msg) =>
            v ? '<button data-minute="' + v.t + '">' + msg + ' ' + v.t + '분</button>' : ''
          return (
            '<article><h3>' +
            labels[j] +
            '　·　' +
            gates[gate] +
            '</h3>' +
            (data
              ? '<table><thead><tr><th>점 수</th><th>내부 B</th><th>차이 (%p)</th><th>FDC</th><th>판정</th></tr></thead><tbody>' +
                data +
                '</tbody></table>'
              : '<p>연결된 관측점이 14개 이상인 영역이 없습니다.</p>') +
            '<div>' +
            jump(record, '첫 쌍') +
            jump(loss, '이후 마지막 쌍 미검출') +
            '</div></article>'
          )
        })
        .join('')
      for (const b of $('audit9').querySelectorAll('[data-minute]'))
        b.onclick = () => goto(+b.dataset.minute)
    }
    function clock() {
      if (!r?.layer) return
      const i = +nav.value
      snap = r.series[i]
      grid = r.layer.subarray(i * xyz.length * 2, (1 + i) * xyz.length * 2)
      $('time9').textContent = snap.t + '분'
      $('fine9').textContent =
        (snap.t % 10 ? '1분 보조 관측 · 연속 시간 미산정' : '10분 간격 판정') +
        '　·　FDC 유사 ' +
        snap.fdc +
        '개'
      $('maxT9').textContent = r.duration + '분'
      $('back9').disabled = i === 0
      $('forward9').disabled = i === r.series.length - 1
      const e = endpoint(r)
      const min = e.original[k][3],
        next = e.tissue[k][3]
      $('interpret9').textContent =
        '6시간 판정　·　' +
        $('cut9').value +
        '에서 전체 ' +
        min +
        '분, 실질 ' +
        next +
        '분입니다. ' +
        (r.id === 'native-302-302-302-base' && k === 1
          ? '340분에 전체 관측점 중 (48, 0, 36) µm 한 곳을 빼면 두 영역으로 갈라집니다. 이 지점은 피막하동에 있습니다.'
          : '영역의 연결 여부와 두 소포 후보가 120분간 분리되어 유지되는지는 따로 평가합니다.')
      showSlice()
      plot()
      audit()
    }
    const goto = (t) => {
      if (!r) return
      nav.value = r.series.reduce(
        (index, v, i) => (Math.abs(v.t - t) < Math.abs(r.series[index].t - t) ? i : index),
        0,
      )
      clock()
    }
    function matrix() {
      const cohort = $('table9').value
      const sub = runs.filter((a) =>
        cohort === 'native'
          ? a.mode === 'native'
          : cohort === 'test'
            ? a.mode === 'fixed' && a.P === 301 && a.M === 301
            : a.mode === 'fixed' && a.condition === 'base',
      )
      const h = ['조건', 'FRC', '배치', '운동', '전체 · 분', '실질 · 분', 'FDC 유사']
      const paint = (n, j) =>
        '<b class="' + (n >= 120 ? 'pass9' : '') + (j ? '' : ' old9') + '">' + n + '</b>'
      sub.sort(
        (a, b) =>
          Object.keys(labels).indexOf(a.condition) - Object.keys(labels).indexOf(b.condition) ||
          a.F - b.F ||
          a.P - b.P ||
          a.M - b.M,
      )
      $('matrix9').innerHTML =
        '<div class="hdr9">' +
        h.map((v) => '<span>' + v + '</span>').join('') +
        '</div>' +
        sub
          .map((a) => {
            const e = endpoint(a)
            return (
              '<button class="' +
              (a === r ? 'chosen9' : '') +
              '" data-key="' +
              a.id +
              '"><span>' +
              (a.mode === 'native' ? (a.F === a.M ? '원본' : '운동 교환') : labels[a.condition]) +
              '</span><b>' +
              a.F +
              '</b><b>' +
              a.P +
              '</b><b>' +
              a.M +
              '</b>' +
              paint(e.original[k][3], 0) +
              paint(e.tissue[k][3], 1) +
              '<b>' +
              e.fdc +
              '</b></button>'
            )
          })
          .join('')
      for (const b of $('matrix9').querySelectorAll('button'))
        b.onclick = () => {
          const a = byId.get(b.dataset.key)
          preset(a, cohort, 360)
          $('factors').scrollIntoView({ block: 'start', behavior: 'smooth' })
        }
    }
    const mode = () => {
      const native = group() === 'native',
        test = group() === 'test'
      $('single9').hidden = !native
      $('farm9').hidden = native
      $('parm9').hidden = test || native
      $('marm9').hidden = test
      $('test9').hidden = !test
      const m = $('M9').value
      $('M9').replaceChildren(
        ...[
          ...new Set(
            runs
              .filter((v) => v.mode === (native ? 'native' : 'fixed') && v.condition === 'base')
              .map((v) => v.M),
          ),
        ]
          .sort()
          .map((v) => new Option(String(v), String(v))),
      )
      if (Array.from($('M9').options).some((o) => o.value === m)) $('M9').value = m
    }
    async function load(t = snap?.t ?? 340) {
      const native = group() === 'native',
        test = group() === 'test',
        F = native ? +$('orig9').value : +$('F9').value,
        P = native ? F : test ? 301 : +$('P9').value,
        M = test ? 301 : +$('M9').value
      const id = [native ? 'native' : 'fixed', F, P, M, test ? $('condition9').value : 'base'].join(
        '-',
      )
      const chosen = byId.get(id)
      if (!chosen) {
        toast('이 조합의 기록이 없습니다.', true)
        return
      }
      const now = ++flag
      $('launch9').disabled = true
      await hydrate(chosen)
      if (now !== flag) return
      r = chosen
      $('launch9').disabled = false
      nav.max = r.series.length - 1
      goto(t)
      matrix()
    }
    function preset(a, cohort, t) {
      $('cohort9').value = cohort
      mode()
      $('orig9').value = $('F9').value = a.F
      $('P9').value = a.P
      $('M9').value = a.M
      $('condition9').value = a.condition
      load(t)
    }
    $('condition9').innerHTML = Object.entries(labels)
      .filter(([v]) => runs.some((a) => a.condition === v))
      .map(([v, n]) => option(v, n))
      .join('')
    for (const name of ['orig9', 'F9', 'P9', 'M9', 'condition9']) $(name).onchange = () => load()
    $('cohort9').onchange = () => {
      mode()
      $('table9').value = group()
      load()
    }
    $('table9').onchange = matrix
    $('cut9').onchange = () => {
      k = $('cut9').selectedIndex
      clock()
      matrix()
    }
    $('z9').oninput = showSlice
    $('probe9').onclick = () => {
      mark = xyz.findIndex((v) => String(v) === '48,0,36')
      $('z9').value = 36
      showSlice()
    }
    for (const j of [0, 1]) {
      const el = $('canvas9' + j)
      el.onclick = (e) => {
        if (view3D) return
        const b = el.getBoundingClientRect(),
          x = ((e.clientX - b.left) * 960) / b.width,
          y = ((e.clientY - b.top) * 570) / b.height
        const m = xyz.findIndex(
          (v) => v[2] === activePlane() && Math.abs(px(v) - x) <= 17 && Math.abs(py(v) - y) <= 17,
        )
        if (m >= 0) {
          mark = m
          showSlice()
        }
      }
    }
    const setView = (v) => {
      view3D = v
      $('zcontrol9').hidden = view3D
      $('frcview9').hidden = !view3D
      $('legend2d9').hidden = view3D
      $('legend3d9').hidden = !view3D
      $('plane9').classList.toggle('sel', !v)
      $('vol9').classList.toggle('sel', v)
      for (const j of [0, 1]) $('canvas9' + j).classList.toggle('volume9', v)
      showSlice()
    }
    $('plane9').onclick = () => setView(false)
    $('vol9').onclick = () => setView(true)
    $('reset9').onclick = camera.reset
    $('frc9').onchange = showSlice
    $('chart9').onclick = (e) => {
      const rect = $('chart9').getBoundingClientRect()
      const w = Math.max(340, rect.width)
      goto(((((e.clientX - rect.left) * w) / rect.width - 46) * r.duration) / (w - 64))
    }
    new ResizeObserver(() => {
      if (r?.layer && $('chart9').clientWidth) plot()
    }).observe($('chart9'))
    nav.oninput = clock
    $('back9').onclick = () => {
      nav.stepDown()
      clock()
    }
    $('forward9').onclick = () => {
      nav.stepUp()
      clock()
    }
    $('end9').onclick = () => goto(360)
    $('launch9').onclick = () =>
      launch({ ...r.cfg, trial: r.id, ...(r.mode === 'fixed' ? { bankF: r.F, bankP: r.P } : {}) })
    $('example9').onclick = () => {
      setView(false)
      $('cut9').selectedIndex = k = 1
      $('probe9').click()
      $('table9').value = 'native'
      preset(byId.get('native-302-302-302-base'), 'native', 340)
    }
    $('results9').onclick = () => {
      const data = [
        [
          'trial',
          'F',
          'P',
          'M',
          'condition',
          'minute',
          'cut',
          'view',
          'regions',
          'candidates',
          'pairs',
          'minutes',
          'giant',
          'largestFraction',
          'connection',
          'B',
          'T',
          'FDC',
        ],
      ]
      for (const a of runs)
        for (const s of a.series)
          for (const [i, v] of ['original', 'tissue'].entries())
            for (let q = 0; q < 3; q++)
              data.push([
                a.id,
                a.F,
                a.P,
                a.M,
                a.condition,
                s.t,
                65 + 5 * q,
                v,
                ...s[v][q],
                s.saddle[i],
                s.b,
                s.tCells,
                s.fdc,
              ])
      save('Lymphverve-series.csv', csv(data))
    }
    $('alln9').textContent = xyz.length.toLocaleString() + '곳'
    $('maskn9').textContent = allow.filter(Boolean).length.toLocaleString() + '곳'
    $('wait9').hidden = true
    $('suite9').hidden = false
    mode()
    k = 1
    await load(340)
  } catch (e) {
    $('wait9').hidden = false
    $('wait9').textContent = '실험 기록 읽기 실패 · ' + e.message
    console.error(e)
  }
}
