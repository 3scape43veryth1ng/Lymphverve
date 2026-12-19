import { projectSection } from './section.js'
import { grid8 as g, kinds } from './anatomy.js'
export function freeze(sim) {
  const { cells, nodes, scale, fluid: f } = sim,
    h = f.hyd
  const rows = cells.map((a) => [
    a.uid,
    a.t,
    a.x * scale,
    a.y * scale,
    a.z * scale,
    a.i,
    a.rad * sim.packet,
    a.speed * 60,
    a.erk,
    a.akt,
    a.nfk,
    a.src,
    a.r7,
    a.r5,
    a.strain,
    a.traction,
    a.birth,
    a.entry,
    a.path,
    a.n,
    a.rank,
    a.fdc,
    a.mrc,
    a.high,
    a.low,
    a.cx,
    sim.prior.w19 * a.c19 + (1 - sim.prior.w19) * a.c21,
    a.lt,
    a.source,
  ])
  const net = nodes.map((a) => [a.x * scale, a.y * scale, a.z * scale, a.uid])
  const links = sim.edges.map((e) => [e.i, e.j, e.strain, e.force, e.rest * sim.packet])
  return {
    scale,
    rows,
    net,
    links,
    initial: sim.initial,
    cfg: sim.cfg,
    packet: sim.packet,
    events: sim.events,
    prior: sim.prior,
    time: sim.time,
    stat: sim.metrics(),
    fields: [h.P, h.speed, ...f.c, f.bound, ...h.v, f.K],
    traces: f.traces.map((x) => [...x.p, x.idx]),
  }
}
export const columns = [
  'uid',
  'type',
  'x_um',
  'y_um',
  'z_um',
  'voxel',
  'radius_um',
  'speed_um_min',
  'ERK',
  'AKT',
  'NFkB',
  'proximal',
  'CCR7',
  'CXCR5',
  'strain',
  'tension',
  'arrival_s',
  'entryHEV_zero_based',
  'path_um',
  'contacts',
  'FRC_index',
  'FDC',
  'MRC',
  'TRC_hi',
  'TRC_lo',
  'CXCL13_source',
  'CCL_source',
  'LT',
  'origin',
]
export const fields = [
  'p_mPa',
  'speed_um_s',
  'CXCL13',
  'CCL19',
  'CCL21',
  'IL7',
  'bound21',
  'vx_um_s',
  'vy_um_s',
  'vz_um_s',
  'relativeK',
]
export function adapt(frame) {
  const { rows, scale, stat } = frame
  const sites = rows.map((a) => [a[2], a[3], a[4]])
  const geometry = { sites, s: scale, axisLimits: [275 * scale, 350 * scale, 198 * scale] }
  const sim = {
    geometry,
    anatomy: (axes, d, h) => projectSection(frame, axes, d, h),
    seed: frame.cfg.seed,
    displayName: 'Physical model',
    seconds: frame.time,
    cfg: frame.cfg,
    stat,
    organic: rows.map((a) => ({
      id: kinds[a[1]] + '-' + a[0],
      k:
        a[1] !== 4
          ? kinds[a[1]]
          : a[21] >= 0.5
            ? 'FDC'
            : a[22] > 0.4
              ? 'MRC'
              : a[23] > a[24]
                ? 'high'
                : 'low',
      node: a[1] === 4 ? [a[21], a[25], a[26], a[27]].map((v) => v * 1e4) : null,
    })),
    parameters: frame.prior,
    frames: [{ time: frame.time / 60 }],
  }
  return sim
}
export function gridRows(frame) {
  return [
    [
      'voxel',
      'x_um',
      'y_um',
      'z_um',
      'region',
      'pressure_port',
      'blood_weight',
      ...fields,
      ...(frame.fieldNames?.slice(4) ?? []),
    ],
    ...g.active.map((i) => [
      i,
      ...g.pos[i].map((x) => x * frame.scale),
      g.region[i],
      g.port[i],
      g.blood[i],
      ...frame.fields.map((f) => f[i]),
      ...(frame.extraFields ?? []).map((f) => f[i]),
    ]),
  ]
}
