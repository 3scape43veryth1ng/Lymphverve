import { Model, phase } from './model.js'
import { Experiment } from './observer.js'
let s, trial
export function snapshot(s, trial, full = false) {
  const points = new Int32Array(s.cells.length * 4)
  points.fill(-1)
  for (const c of s.cells)
    if (!c.left) {
      const k = 4 * c.uid
      points[k] = c.pos
      points[k + 1] = c.type
      points[k + 2] = phase(c)
      points[k + 3] = c.partner?.uid ?? -1
    }
  const display = s.frc.map((a) => [a.id, a.fdc, a.lt, a.antigen, a.mrc, a.high, a.low])
  const fields = Float32Array.from(
    { length: s.sites.length * 4 },
    (_, i) => s.fields[[0, 1, 5, 4][i % 4]][i >> 2],
  )
  return {
    type: 'frame',
    time: s.time,
    history: s.history,
    regions: trial.ob.regions,
    points,
    display,
    fields,
    ...(full
      ? {
          geometry: {
            sites: s.sites.map((p) => [p.x, p.y, p.z, p.u, p.v, p.w]),
            summary: s.summary,
            s: s.s,
            edges: s.edges.map((e) => [e.a.id, e.b.id, e.pipe]),
            cfg: s.cfg,
          },
        }
      : {}),
  }
}
const details = (c) => ({
  uid: c.uid,
  type: c.type,
  state: phase(c),
  entered: c.entered,
  left: c.left,
  site: c.pos,
  partner: c.partner?.uid ?? -1,
  contact: c.contact,
  receptor: c.r,
  path: c.path,
  activation: c.act,
  firstActive: c.first,
  firstBranch: c.firstFate,
  signal: c.stim,
  pMHC: c.present,
  antigen: c.load,
  ICOS: c.icos,
  CD40: c.cd40,
  IL21: c.il21,
  help: c.help,
  CCR7: c.c7,
  CXCR5: c.x5,
  BCL6: c.bcl6,
  PRDM1: c.prdm,
  IRF4: c.irf,
  support: c.support,
  CD28: c.cd28,
  TCR: c.tCR,
  LT: c.node?.lt ?? 0,
  FDC: c.node?.fdc ?? 0,
  MRC: c.node?.mrc ?? 0,
  CXCL13: c.node?.cx ?? 0,
  CCL: c.node?.cc ?? 0,
  BAFF: c.node?.ba ?? 0,
  IL7: c.node?.il ?? 0,
})
export function respond({ data: m }) {
  try {
    if (m.action === 'init') {
      s = new Model(m.cfg)
      trial = new Experiment(s)
    } else if (m.action === 'step') {
      for (let k = 0; k < m.n && s.time < 600; k++) trial.step()
    } else if (m.action === 'detail') {
      postMessage({ type: 'detail', cell: details(s.cells[m.id]) })
      return
    } else if (m.action === 'export') {
      const body =
        m.key === 'history'
          ? s.history
          : m.key === 'centers'
            ? trial.centers
            : m.key === 'pairs'
              ? [...s.closed, ...s.pairs.map((p) => s.record(p))]
              : m.key === 'network'
                ? s.edges.map((e) => ({
                    from: e.a.id,
                    to: e.b.id,
                    length: e.dist,
                    conduit: +e.pipe,
                    x: e.a.x,
                    y: e.a.y,
                    z: e.a.z,
                    X: e.b.x,
                    Y: e.b.y,
                    Z: e.b.z,
                  }))
                : s.cells
                    .filter((c) => !c.left)
                    .map((c) => {
                      const { x, y, z } = s.sites[c.pos]
                      return { ...details(c), x, y, z }
                    })
      postMessage({ type: 'export', key: m.key, body, time: s.time })
      return
    }
    const r = snapshot(s, trial, m.action === 'init')
    if (m.id != null && s.cells[m.id]) r.cell = details(s.cells[m.id])
    postMessage(r, [r.points.buffer, r.fields.buffer])
  } catch (e) {
    postMessage({ type: 'fail', error: String(e) })
  }
}
if (typeof self !== 'undefined') self.onmessage = respond
