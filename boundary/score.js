import fs from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { Assay, cuts, components, inherit, verify } from './assay.js'
import { volumeScale, d2 } from '../naive/tissue.js'
const [dir, ...files] = process.argv.slice(2)
fs.mkdirSync(dir, { recursive: true })
for (const f of files) {
  const src = JSON.parse(gunzipSync(fs.readFileSync(f)))
  const { sites, config, arm, seed, nodes, frames, history } = src
  const locations = sites.map(([x, y, z], id) => ({ x, y, z, id }))
  const sim = {
    sites: locations,
    frc: nodes.map((i) => ({ ...locations[i] })),
    s: volumeScale * config.size,
  }
  const assay = new Assay(sim)
  const nearest = locations.map((p) => {
    let best = Infinity,
      j = -1
    for (const q of assay.points) {
      let d = d2(p, q)
      if (d < best) {
        best = d
        j = q.id
      }
    }
    return j
  })
  const result = frames.map((frame, i) => {
    const buf = Buffer.from(frame.uid, 'base64')
    const uid = new Int32Array(buf.buffer, buf.byteOffset, locations.length)
    for (let j = 0; j < nodes.length; j++) sim.frc[j].fdc = frame.nodes[j][1]
    const labels = Int8Array.from(uid, (j) => (j < 0 ? -1 : j % 2))
    const t = assay.sample(labels)
    const face = components(assay.points, 0.7, true)
    return { uid, t, face }
  })
  const events = []
  function cells(frame, g) {
    const ids = new Set(),
      { uid, t } = frame
    for (let j = 0; j < uid.length; j++)
      if (uid[j] >= 0 && uid[j] % 2 && t[1].map[nearest[j]] === g.id) ids.add(uid[j])
    return ids
  }
  const series = result.map(({ t, face }, i) => {
    for (const [a, b, c] of t[1].events) {
      const A = cells(result[i - 1], a),
        B = cells(result[i - 1], b)
      const next = result.slice(i, i + 4)
      const sustained =
        next.length === 4
          ? +verify(
              a,
              b,
              next.map((u) => u.t[1]),
            )
          : null
      const strict = t[2].large.filter((g) => inherit(g, t[1])?.q === c).length
      const faceParts = face.large.filter((g) => inherit(g, t[1])?.q === c).length
      const e = {
        arm,
        seed,
        minute: i * 10,
        size1: a.n,
        size2: b.n,
        joined: c.n,
        candidates: +!!a.r + +!!b.r,
        persistent: +(a.r?.streak >= 4) + +(b.r?.streak >= 4),
        strict,
        faceParts,
        sustained,
        start1: A.size,
        start2: B.size,
      }
      for (const [name, offset] of [
        ['now', 0],
        ['later', 3],
      ]) {
        if (offset && !sustained) continue
        const dest = cells(result[i + offset], offset ? inherit(a, result[i + offset].t[1]).q : c)
        for (const [k, set] of [A, B].entries())
          e[name + (k + 1)] = Array.from(set).filter((u) => dest.has(u)).length
      }
      events.push(e)
    }
    const h = history[i]
    return {
      minute: i * 10,
      excess: h.Bexcess,
      fdc: h.fdc,
      face: face.large.length,
      faceGiant: face.giant,
      stats: t.map((u) => u.measures),
      regions: t[1].regions,
    }
  })
  const output = { arm, seed, summary: src.summary, config, events, series }
  fs.writeFileSync(dir + '/' + arm + '-' + seed + '.json', JSON.stringify(output))
  const end = series.at(-1)
  console.log(
    arm,
    seed,
    end.excess.toFixed(2),
    end.fdc,
    ...end.stats.map((u) => [u.count, u.share.toFixed(2), u.old30, u.minutes].join('/')),
    events.length,
    events.filter((e) => e.sustained).length,
  )
}
