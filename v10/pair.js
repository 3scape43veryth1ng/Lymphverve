import { $, save } from '../atlas/utils.js'
import { csv } from '../atlas/data.js'

const label = (r) => [r.F, r.P, r.M].join('-')
const tone = (n) => (n >= 120 ? '#71ebd4' : '#ffbe7b')
export function hexes(canvas, data) {
  // This is a material cross-section of cells, independent of the 3D assay.
  const ctx = canvas.getContext('2d'),
    w = canvas.width,
    h = canvas.height,
    scale = Math.min(w / 230, h / 268)
  ctx.clearRect(0, 0, w, h)
  ctx.save()
  ctx.translate(w * 0.55, h * 0.5)
  ctx.rotate(-0.32)
  ctx.scale(scale, -scale)
  for (const [a, b, n, total] of data) {
    const x = 9 * (a + b * 0.5),
      y = (9 * Math.sqrt(3) * b) / 2,
      p = n / total
    const colors = [
      [57, 226, 204],
      [173, 134, 255],
    ]
    const color = colors[0].map((x, i) => Math.round(x * (1 - p) + colors[1][i] * p))
    ctx.fillStyle = 'rgba(' + color.join(',') + ',' + Math.min(0.98, 0.32 + total * 0.14) + ')'
    ctx.beginPath()
    for (let j = 0; j < 6; j++) {
      const k = (Math.PI / 3) * j + Math.PI / 6
      ctx.lineTo(x + 4.9 * Math.cos(k), y + 4.9 * Math.sin(k))
    }
    ctx.closePath()
    ctx.fill()
  }
  ctx.restore()
  ctx.fillStyle = '#aabed4'
  ctx.fillRect(26, h - 25, scale * 25, 2)
  ctx.font = '18px Arial'
  ctx.fillText('25 µm', 26, h - 34)
}
export function pairs(rows) {
  const archive = JSON.parse($('hex10').textContent)
  if (!archive || !rows.length) {
    $('pairs10').hidden = true
    return
  }
  const ids = ['before10', 'after10']
  const order = [...rows].sort((a, b) => a.M - b.M || a.P - b.P || a.F - b.F)
  ids.forEach((k, i) => {
    $(k).replaceChildren(
      ...order.map((row) => new Option('F ' + row.F + '　P ' + row.P + '　M ' + row.M, label(row))),
    )
    $(k).value = label(order[i] ?? order[0])
    $(k).onchange = draw
  })
  function draw() {
    const hour = +$('hour10').value
    $('hourValue10').textContent = hour + ' h'
    ids.forEach((k, i) => {
      const tag = $(k).value
      const row = rows.find((v) => label(v) === tag)
      const time = row.history[hour * 6]
      hexes($('hexMap' + i), archive[tag][hour])
      const count = $('region10').value === 'tissue' ? time[3] : time[5]
      $('hexMeta' + i).textContent = '3D peaks ' + count + ' · FDC-like cells ' + time[4]
      const m = time[$('region10').value === 'tissue' ? 2 : 1]
      $('hexCount' + i).textContent = m + ' min'
      $('hexCount' + i).style.color = tone(m)
      const bars = row.history.map((frame, j) => {
        const y = frame[$('region10').value === 'tissue' ? 2 : 1]
        return (
          '<i title="' +
          j * 10 +
          ' min ·  ' +
          y +
          ' min sustained" style="height:' +
          Math.max(2, y / 3.6) +
          '%;background:' +
          tone(y) +
          ';opacity:' +
          (j <= hour * 6 ? 1 : 0.25) +
          '"></i>'
        )
      })
      $('timeline' + i).innerHTML = bars.join('')
    })
  }
  $('region10').onchange = draw
  $('hour10').oninput = draw
  $('pairsCSV10').onclick = () =>
    save(
      'paired-series.csv',
      csv([
        [
          'F',
          'P',
          'M',
          'time_s',
          'all_minutes',
          'tissue_minutes',
          'tissue_components',
          'fdc_like',
          'all_components',
        ],
        ...order.flatMap((r) => r.history.map((t) => [r.F, r.P, r.M, ...t])),
      ]),
    )
  draw()
}
