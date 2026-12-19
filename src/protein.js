import af from '../data/af.json' with { type: 'json' }
import { Random } from './simulation.js'
export { af }
// Overdamped, dimensionless Cα elastic network. Nonbonded radial forces use
// a attractive/repulsive 12-6 contact well about the native distance.
export class Network {
  constructor(model) {
    this.model = model
    this.xyz = model.xyz.map((p) => p.slice())
    this.pairs = []
    this.rng = new Random(64)
    this.forces = this.xyz.map(() => [0, 0, 0])
    for (let i = 1; i < this.xyz.length; i++)
      for (let j = 0; j < i; j++) {
        const a = this.xyz[i],
          b = this.xyz[j],
          l = Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2])
        if (l < 10) this.pairs.push([i, j, l])
      }
  }
  step(T = 1) {
    const { xyz: x, forces: f, rng } = this,
      dt = 0.002
    for (let i = 0; i < f.length; i++)
      for (let k = 0; k < 3; k++) f[i][k] = 0.6 * (this.model.xyz[i][k] - x[i][k])
    for (const [i, j, r0] of this.pairs) {
      const a = x[i],
        b = x[j],
        u = a[0] - b[0],
        v = a[1] - b[1],
        w = a[2] - b[2],
        d = Math.sqrt(u * u + v * v + w * w),
        q = (r0 / d) ** 6
      const force = i - j === 1 ? (32 * (r0 - d)) / d : Math.min(20, (2.4 * q * (q - 1)) / d ** 2)
      for (let k = 0; k < 3; k++) {
        const z = force * (a[k] - b[k])
        f[i][k] += z
        f[j][k] -= z
      }
    }
    let rms = 0
    for (let i = 0; i < x.length; i++)
      for (let j = 0; j < 3; j++) {
        x[i][j] += dt * f[i][j] + Math.sqrt(0.24 * T * dt) * rng.norm()
        rms += (x[i][j] - this.model.xyz[i][j]) ** 2
      }
    return Math.sqrt(rms / x.length)
  }
}
export function molecule(el, model) {
  let net = new Network(model),
    yaw = 0.52,
    pitch = -0.2,
    drag = null,
    rms = 0,
    loop,
    active = true,
    heat = 1,
    prev = 0
  const c = el.getContext('2d'),
    w = el.width,
    h = el.height
  const scale = (0.45 * h) / Math.max(...net.xyz.map((p) => Math.hypot(...p)))
  el.onpointerdown = (e) => {
    el.setPointerCapture(e.pointerId)
    drag = [e.clientX, e.clientY]
  }
  el.onpointermove = (e) => {
    if (drag) {
      yaw += (e.clientX - drag[0]) * 0.014
      pitch += (e.clientY - drag[1]) * 0.014
      drag = [e.clientX, e.clientY]
    }
  }
  el.onpointerup = el.onpointercancel = () => (drag = null)
  function draw(time) {
    loop = requestAnimationFrame(draw)
    if (time - prev < 48) return
    prev = time
    if (active) {
      rms = net.step(heat)
      if (!drag) yaw += 0.006
    }
    const a = Math.cos(yaw),
      b = Math.sin(yaw),
      u = Math.cos(pitch),
      v = Math.sin(pitch)
    const points = net.xyz.map(([x, y, z], i) => [
      w / 2 + scale * (x * a - z * b),
      h / 2 + scale * (y * u - (x * b + z * a) * v),
      y * v + (x * b + z * a) * u,
      i,
    ])
    const order = points.slice().sort((p, q) => p[2] - q[2])
    c.clearRect(0, 0, w, h)
    c.lineCap = 'round'
    for (const p of order) {
      const i = p[3],
        k = model.confidence[i],
        q = points[i - 1]
      c.globalAlpha = Math.min(1, Math.max(0.32, 0.74 + p[2] * 0.009))
      c.strokeStyle = k >= 90 ? '#4c95fc' : k >= 70 ? '#69e5f8' : k >= 50 ? '#ffdb64' : '#ff8751'
      if (q) {
        c.lineWidth = 8
        c.beginPath()
        c.moveTo(p[0], p[1])
        c.lineTo(q[0], q[1])
        c.stroke()
      }
      c.fillStyle = '#dcfaff'
      c.beginPath()
      c.arc(p[0] - 1, p[1] - 1, 2.7, 0, Math.PI * 2)
      c.fill()
    }
    document.querySelector('#rms').textContent = rms.toFixed(3) + ' Å'
  }
  draw(100)
  return {
    stop() {
      cancelAnimationFrame(loop)
    },
    toggle() {
      return (active = !active)
    },
    heat(x) {
      heat = x
    },
  }
}
