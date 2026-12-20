import { readRNA } from './model.js'
import { colors } from '../v14/model.js'

// Bounded plotting sample only. Simulation and export use the entire graph.
export function chart(m, h, select, symbol) {
  const $ = (id) => document.getElementById(id)
  const ref = m.ref,
    info = m.rnaModel.info
  const canvas = $('network'),
    c = canvas.getContext('2d')
  const points = new Map(),
    groups = ['B', 'CD4', 'CD8']
  const ordered = info.filter((a) => a.pt !== null)
  if (ordered.some((a) => a.group === 'Stroma')) groups.push('Stroma')
  const step = groups.length === 4 ? 73 : 97,
    base = groups.length === 4 ? 48 : 64
  const stride = Math.max(1, Math.ceil(ordered.length / 1400))
  const focus = new Set([m.rna[h], ...(m.rnaModel.adjacent[m.rna[h]] ?? [])])
  const visible = ordered
    .filter((a, i) => i % stride === 0 || focus.has(a.id))
    .sort((a, b) => a.pt - b.pt)
  const included = new Set(visible.map((r) => r.id))
  const edges = ref.links.filter(([i, j]) => included.has(i) && included.has(j))
  const gene = $('graphGene')
  gene.replaceChildren(new Option('Separate points', ''))
  const names = new Set(ref.genes)
  if (ref.observed?.symbols.includes(symbol)) names.add(symbol)
  for (const name of [...names].sort()) gene.add(new Option(name, name))
  gene.value = names.has(symbol) ? symbol : 'CCR7'
  let top = 0
  function layout() {
    points.clear()
    const values = []
    for (const r of visible)
      values[r.id] = gene.value && r.pt !== null ? readRNA(ref, r.id, gene.value).value : 0
    top = Math.max(...visible.map((r) => values[r.id]))
    for (const r of visible) {
      const line = groups.indexOf(r.group === 'Treg' ? 'CD4' : r.group === 'Plasma' ? 'B' : r.group)
      const x = 82 + r.pt * 559,
        y = base + line * step + (top ? 27 - (54 * values[r.id]) / top : 0)
      // Small offsets avoid covering records at the same expression level.
      let offset = 0
      for (const d of top
        ? [0, -2, 2, -3, 3]
        : [0, -12, 12, -24, 24, -36, 36, -6, 6, -18, 18, -30, 30]) {
        if (top && (values[r.id] === 0 || values[r.id] === top) && d !== 0) continue
        offset = d
        if (
          ![...points.values()].some((p) => (p.x - x) ** 2 + (p.y - y - d) ** 2 < (top ? 9 : 118))
        )
          break
      }
      points.set(r.id, {
        x,
        y: y + offset,
        line,
        root:
          r.group === 'Stroma'
            ? ref.categories.type[r.t] === ref.stromalRoot
            : r.state === 'Naive' && r.group === groups[line],
        value: values[r.id],
      })
    }
  }
  layout()
  gene.onchange = () => {
    layout()
    paint()
  }
  const agents = new Map()
  for (let j = 0; j < m.rows.length; j++)
    if (m.alive[j] && !agents.has(m.rna[j])) agents.set(m.rna[j], j)
  if (m.alive[h]) agents.set(m.rna[h], h)
  let current = points.has(m.rna[h]) ? m.rna[h] : points.keys().next().value
  $('graphCaption').textContent =
    points.size +
    ' shown · ' +
    ordered.length +
    ' ordered of ' +
    ref.rows.length +
    ' RNA records · ' +
    ref.links.length +
    ' links · full reference across donors'
  function paint() {
    c.setTransform(2, 0, 0, 2, 0, 0)
    c.clearRect(0, 0, 676, 345)
    c.font = '12px IBM Plex Mono'
    for (let k = 0; k <= 5; k++) {
      const x = 82 + (559 * k) / 5
      c.fillStyle = '#90a6be'
      c.fillText((k / 5).toFixed(1), x - 10, 328)
      c.fillStyle = '#1a2c42'
      c.fillRect(x, 15, 1, 284)
    }
    groups.forEach((name, j) => {
      c.font = 'bold 13px Inter'
      c.fillStyle = colors[j]
      c.fillText(name, 17, base + j * step)
      c.fillStyle = '#90a6be'
      c.font = '11px IBM Plex Mono'
      c.fillText(
        'n=' + [...points.values()].filter((p) => p.line === j).length,
        17,
        base + 18 + j * step,
      )
      if (gene.value) {
        c.fillText(top.toFixed(1), 52, base - 24 + step * j)
        c.fillText('0', 65, base + 30 + step * j)
        c.fillStyle = '#35485a'
        c.fillRect(76, base + 27 + j * step, 571, 1)
      }
    })
    for (const [i, j] of edges) {
      const p = points.get(i),
        q = points.get(j)
      if (!p || !q) continue
      c.strokeStyle = current === i || current === j ? '#f1dc99' : '#93abcc37'
      c.lineWidth = current === i || current === j ? 1.5 : 1
      c.beginPath()
      c.moveTo(p.x, p.y)
      c.lineTo(q.x, q.y)
      c.stroke()
    }
    for (const [i, p] of points) {
      c.fillStyle = colors[p.line]
      c.beginPath()
      c.arc(p.x, p.y, 4.2, 0, 2 * Math.PI)
      c.fill()
      if (p.root) {
        c.lineWidth = 1.4
        c.strokeStyle = '#efffff'
        c.stroke()
      }
    }
    const q = points.get(current)
    c.beginPath()
    c.arc(q.x, q.y, 8.2, 0, 2 * Math.PI)
    c.strokeStyle = '#fee285'
    c.lineWidth = 2
    c.stroke()
    const r = info[current],
      agent = agents.get(current)
    $('nodeInfo').textContent =
      'RNA #' +
      (current + 1) +
      ' · ' +
      ref.categories.type[r.t] +
      ' · ' +
      r.pt.toFixed(3) +
      (gene.value ? ' · ' + gene.value + ' ' + q.value.toFixed(2) : '') +
      ' · root SD ' +
      (ref.uncertainty[current]?.toFixed(3) ?? '—') +
      ' · ' +
      (agent === undefined ? 'No resident linked' : 'Agent ' + (agent + 1))
    $('follow').disabled = agent === undefined
  }
  canvas.onclick = (e) => {
    const x = (e.offsetX * 676) / canvas.clientWidth,
      y = (e.offsetY * 345) / canvas.clientHeight
    let best = 16 ** 2
    for (const [j, p] of points) {
      const d = (x - p.x) ** 2 + (y - p.y) ** 2
      if (d < best) {
        best = d
        current = j
      }
    }
    paint()
  }
  $('follow').onclick = () => {
    const j = agents.get(current)
    if (j === undefined) return
    $('graph').close()
    $('all').click()
    select(j)
  }
  $('graph').showModal()
  paint()
}
