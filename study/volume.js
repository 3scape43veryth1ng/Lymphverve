// Orthographic view of measured 3D probe counts and simulated FRC segments.
// This renderer never sends state to the simulation.
export function volumeView(xyz, allow, repaint, select) {
  let yaw = -0.39,
    pitch = 0.5,
    mag = 1,
    drag = null
  const hit = [[], []]
  const reset = () => {
    yaw = -0.39
    pitch = 0.5
    mag = 1
    repaint()
  }
  for (let j = 0; j < 2; j++) {
    const canvas = document.querySelector('#canvas9' + j)
    const enabled = () => canvas.classList.contains('volume9')
    canvas.onpointerdown = (e) => {
      if (!enabled()) return
      drag = [e.clientX, e.clientY, yaw, pitch]
      canvas.setPointerCapture(e.pointerId)
    }
    canvas.onpointermove = (e) => {
      if (!drag || !enabled()) return
      yaw = drag[2] + 0.008 * (e.clientX - drag[0])
      pitch = drag[3] + 0.008 * (e.clientY - drag[1])
      repaint()
    }
    canvas.onpointercancel = () => (drag = null)
    canvas.onpointerup = (e) => {
      if (!drag) return
      if (Math.hypot(e.clientX - drag[0], e.clientY - drag[1]) < 4) {
        const rect = canvas.getBoundingClientRect()
        const x = ((e.clientX - rect.left) * 960) / rect.width,
          y = ((e.clientY - rect.top) * 570) / rect.height
        const cand = hit[j].filter((p) => (x - p.x) ** 2 + (y - p.y) ** 2 <= (p.r + 5) ** 2)
        if (cand.length) select(cand.at(-1).i)
      }
      drag = null
    }
    canvas.addEventListener(
      'wheel',
      (e) => {
        if (!enabled()) return
        e.preventDefault()
        mag = Math.max(0.55, Math.min(2.7, mag * Math.exp(-e.deltaY * 0.0015)))
        repaint()
      },
      { passive: false },
    )
  }
  function paint(ctx, j, grid, mark, threshold, nodes, edges, withNet, ink) {
    const Y = Math.sin(yaw),
      C = Math.cos(yaw),
      X = Math.sin(pitch),
      S = Math.cos(pitch),
      k = mag * 2.82
    const project = ([a, b, c]) => {
      const v = -b * Y + c * C
      return { x: 480 + (b * C + c * Y) * k, y: 285 - (a * S - v * X) * k, d: v * S + a * X }
    }
    const pix = xyz.map((p, i) => {
      const b = grid[2 * i],
        t = grid[2 * i + 1],
        f = b / (b + t || 1),
        ok = b >= 50 && f >= threshold
      return {
        ...project(p),
        i,
        f,
        b,
        ok,
        r: (ok ? 9 : b >= 50 ? 4 : 1.8) * Math.sqrt(mag),
        included: !j || allow[i],
      }
    })
    const focal = pix[mark]
    const gradient = ctx.createRadialGradient(480, 300, 0, 480, 300, 460)
    gradient.addColorStop(0, '#13273a')
    gradient.addColorStop(1, '#091321')
    ctx.fillStyle = gradient
    ctx.fillRect(0, 0, 960, 570)
    function orb(p, r, fill, alpha) {
      ctx.fillStyle = fill
      ctx.globalAlpha = alpha
      ctx.beginPath()
      ctx.arc(p.x, p.y, r, 0, Math.PI * 2)
      ctx.fill()
    }
    pix.sort((a, b) => a.d - b.d)
    hit[j] = pix.filter((q) => q.included && q.b >= 50)
    for (const p of pix)
      if (!p.ok || !p.included) {
        orb(
          p,
          p.included ? p.r : 1.4,
          p.included && p.b >= 50 ? ink(p.f, false) : '#8eb8d6',
          p.included ? 0.38 : 0.17,
        )
      }
    const net = nodes.map(project)
    if (withNet) {
      ctx.beginPath()
      for (const [a, b] of edges) {
        ctx.moveTo(net[a].x, net[a].y)
        ctx.lineTo(net[b].x, net[b].y)
      }
      ctx.globalAlpha = 0.36
      ctx.strokeStyle = '#95e9c3'
      ctx.lineWidth = 1.5
      ctx.stroke()
    }
    for (const p of pix)
      if (p.ok && p.included) {
        const f = Math.max(0.32, Math.min(0.98, 0.66 + p.d / 330))
        orb(p, p.r + 4, '#9765ee', f * 0.14)
        orb(p, p.r, ink(p.f, true), f)
        ctx.strokeStyle = '#e7dfff85'
        ctx.lineWidth = 1.2
        ctx.stroke()
        orb({ x: p.x - p.r * 0.3, y: p.y - p.r * 0.35 }, p.r * 0.3, '#f2eaff', 0.54 * f)
      }
    if (withNet)
      net.forEach((a, i) => {
        const high = nodes[i][3] >= 0.5
        orb(a, high ? 6.4 : 4, high ? '#ffc366' : '#a1f0cb', 0.91)
        if (high) {
          ctx.strokeStyle = '#472511aa'
          ctx.lineWidth = 1.7
          ctx.stroke()
        }
      })
    ctx.globalAlpha = 1
    ctx.strokeStyle = '#ffe281'
    ctx.lineWidth = 4
    ctx.beginPath()
    ctx.arc(focal.x, focal.y, 18, 0, Math.PI * 2)
    ctx.stroke()
    ctx.fillStyle = '#bfd1e4'
    ctx.font = '21px Plex,"Noto Sans CJK KR",sans-serif'
    ctx.fillText('회전 · 확대 · 지점 선택', 36, 531)
    ctx.fillRect(925 - 40 * k, 510, 40 * k, 3)
    ctx.fillText('40 µm', 841, 540)
  }
  return { paint, reset }
}
export function nearFrc(p, nodes, links) {
  let n = 0,
    f = 0,
    edges = 0
  const dist = (a, b) => (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
  for (const q of nodes)
    if (dist(p, q) <= 1024) {
      n++
      if (q[3] >= 0.5) f++
    }
  for (const [i, j] of links) {
    const a = nodes[i],
      b = nodes[j]
    const t = Math.max(
      0,
      Math.min(
        1,
        ((p[0] - a[0]) * (b[0] - a[0]) +
          (p[1] - a[1]) * (b[1] - a[1]) +
          (p[2] - a[2]) * (b[2] - a[2])) /
          (dist(a, b) || 1),
      ),
    )
    if (
      dist(
        p,
        [0, 1, 2].map((k) => a[k] + (b[k] - a[k]) * t),
      ) <= 1024
    )
      edges++
  }
  return [n, f, edges]
}
