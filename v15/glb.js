// A static, portable glTF 2.0 snapshot of the same geometry as the live view.
// Vertex coordinates in micrometers are converted to meters on the root node.
import { solid, surface } from './solid.js'
import { colors, groups } from '../v14/model.js'
import { credit } from '../v10/credit.js'
const TAU = 2 * Math.PI
const cross = ([x, y, z], [a, b, c]) => [y * c - z * b, z * a - x * c, x * b - y * a]
const unit = (p) => p.map((x) => x / (Math.hypot(...p) || 1))
const combine = (a, k, b) => a.map((x, d) => x + k * b[d])
const color = {
  afferent: '#49cbc1',
  efferent: '#3be1be',
  artery: '#e7395b',
  vein: '#468afb',
  HEV: '#d980fa',
  capillary: '#b88dd0',
  medullary: '#43cab4',
  cortical: '#50efc2',
  trabecular: '#64b5df',
  sinus: '#52c5ac',
}
function sweep(set, points, radius, res = 10) {
  let n
  const { verts, faces } = set
  for (let i = 0; i < points.length; i++) {
    const p = points[i],
      t = unit(combine(points[Math.min(points.length - 1, i + 1)], -1, points[Math.max(0, i - 1)]))
    if (!n || Math.abs(t.reduce((d, v, k) => d + v * n[k], 0)) > 0.99)
      n = Math.abs(t[1]) < 0.9 ? [0, 1, 0] : [1, 0, 0]
    const b = unit(cross(t, n))
    n = unit(cross(b, t))
    const first = verts.length / 3
    for (let j = 0; j < res; j++) {
      const a = (j * TAU) / res
      verts.push(...combine(combine(p, radius * Math.cos(a), n), radius * Math.sin(a), b))
      if (i) {
        const h = first + j,
          k = first + ((j + 1) % res)
        faces.push(h - res, k - res, h, h, k - res, k)
      }
    }
  }
}
function envelope(set, r) {
  const { verts, faces } = set
  for (let i = 0; i <= 64; i++) {
    const v = Math.cos((i * Math.PI) / 64),
      a = Math.sin((i * Math.PI) / 64)
    for (let j = 0; j < 100; j++) {
      const u = (j * TAU) / 100
      verts.push(...surface(r * a * Math.cos(u), v * r, r * a * Math.sin(u)))
      if (i) {
        const h = i * 100 + j,
          k = 100 * i + ((j + 1) % 100)
        if (i > 1) faces.push(h - 100, k - 100, h)
        if (i < 64) faces.push(h, k - 100, k)
      }
    }
  }
}
export function anatomyGLB(m) {
  if (!m.whole) throw Error('Select the whole node geometry.')
  const root = {
    name: 'Human lymph node · modeled',
    scale: Array(3).fill(m.scale * 1e-6),
    rotation: [1, 0, 0, 0],
    children: [],
    extras: {
      minute: m.minute,
      seed: m.seed,
      credit,
      geometry: 'Illustrative anatomy and transferred spatial fields. Cell glyphs are enlarged.',
    },
  }
  const doc = {
    asset: { version: '2.0', generator: 'Lymphverve', copyright: credit },
    scene: 0,
    scenes: [{ nodes: [0] }],
    nodes: [root],
    meshes: [],
    materials: [],
    accessors: [],
    bufferViews: [],
    buffers: [],
  }
  const parts = []
  let bytes = 0
  function append(array, position) {
    const view =
      doc.bufferViews.push({
        buffer: 0,
        byteOffset: bytes,
        byteLength: array.byteLength,
        target: position ? 34962 : 34963,
      }) - 1
    parts.push(new Uint8Array(array.buffer))
    bytes += array.byteLength
    const item = {
      bufferView: view,
      componentType: position ? 5126 : 5125,
      count: array.length / (position ? 3 : 1),
      type: position ? 'VEC3' : 'SCALAR',
    }
    if (position) {
      item.min = [Infinity, Infinity, Infinity]
      item.max = [-Infinity, -Infinity, -Infinity]
      for (let i = 0; i < array.length; i++) {
        item.min[i % 3] = Math.min(item.min[i % 3], array[i])
        item.max[i % 3] = Math.max(item.max[i % 3], array[i])
      }
    }
    return doc.accessors.push(item) - 1
  }
  function layer(name, hex, opacity, fn) {
    const set = { verts: [], faces: [] }
    fn(set)
    if (!set.verts.length) return
    const rgb = [1, 3, 5].map((k) => (parseInt(hex.slice(k, k + 2), 16) / 255) ** 2.2)
    const material =
      doc.materials.push({
        name,
        doubleSided: true,
        alphaMode: opacity < 1 ? 'BLEND' : 'OPAQUE',
        pbrMetallicRoughness: {
          baseColorFactor: [...rgb, opacity],
          metallicFactor: 0,
          roughnessFactor: 0.65,
        },
      }) - 1
    const p = {
      attributes: { POSITION: append(new Float32Array(set.verts), true) },
      material,
      mode: set.faces.length ? 4 : 0,
    }
    if (set.faces.length) p.indices = append(new Uint32Array(set.faces), false)
    const mesh = doc.meshes.push({ name, primitives: [p] }) - 1
    root.children.push(doc.nodes.push({ name, mesh }) - 1)
  }
  layer('Capsule', '#aadbf6', 0.16, (set) => envelope(set, 1))
  layer('Subcapsular sinus', '#64e1d0', 0.09, (set) => envelope(set, 0.95))
  for (const [name, ink] of Object.entries(color))
    if (m.domain.lines.some((l) => l.kind === name))
      layer(name, ink, 1, (set) => {
        for (const l of m.domain.lines) if (l.kind === name) sweep(set, l.p, l.r)
      })
  layer('FRC scaffold', '#71cbac', 0.28, (set) => {
    const xyz = solid.xy.map((p, i) => p.map((x, k) => x + m.mesh.displacement[k][i]))
    solid.edges.forEach(([i, j], e) => {
      if (m.mesh.enabled[e]) sweep(set, [xyz[i], xyz[j]], 2 + 2 * m.mesh.weight[e], 4)
    })
  })
  groups.forEach((name, g) =>
    layer('Cells · ' + name, colors[g], 1, (set) => {
      for (let h = 0; h < m.rows.length; h++)
        if (m.alive[h] && m.g[h] === g) {
          const p = m.xy.subarray(3 * h, 3 * h + 3)
          if (m.active > 2000) {
            set.verts.push(...p)
            continue
          }
          const r = 31
          const ring = []
          for (let j = -3; j <= 3; j++)
            ring.push([p[0], p[1], p[2] + r * Math.sin((j * Math.PI) / 6)])
          const offset = set.verts.length
          sweep(set, ring, r, 10)
          for (let k = 0; k < 7; k++)
            for (let j = 0; j < 10; j++)
              for (let d = 0; d < 2; d++) {
                const index = offset + 3 * (10 * k + j) + d
                set.verts[index] =
                  p[d] +
                  (set.verts[index] - p[d]) * Math.max(0.015, Math.cos(((k - 3) * Math.PI) / 6))
              }
        }
    }),
  )
  doc.buffers = [{ byteLength: bytes }]
  const encoded = new TextEncoder().encode(JSON.stringify(doc))
  const size = (encoded.length + 3) & ~3,
    total = 28 + size + bytes
  const out = new Uint8Array(total),
    view = new DataView(out.buffer)
  const u = (i, v) => view.setUint32(i, v, true)
  u(0, 0x46546c67)
  u(4, 2)
  u(8, total)
  u(12, size)
  u(16, 0x4e4f534a)
  out.fill(32, 20, 20 + size)
  out.set(encoded, 20)
  u(20 + size, bytes)
  u(24 + size, 0x004e4942)
  let offset = 28 + size
  for (const part of parts) {
    out.set(part, offset)
    offset += part.length
  }
  return out
}
