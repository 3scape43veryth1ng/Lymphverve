import { defaults, genes, codes, signalNames } from './live.js'
import { radius2, zones } from '../mouse/flow.js'
import { params } from './params.js'
export const parameters = {
  ...params,
  gain: ['FDC 분비 배율', 1, 4, 0.5, '×'],
  fdc: ['FDC 성숙', 0, 1, 1, ''],
  cxcr5: ['B세포 CXCR5', 0, 1, 1, ''],
  locality: ['FRC 신호 국소성', 0, 1, 1, ''],
  feedback: ['LT 입력', 0, 1.5, 0.1, '×'],
  spatial: ['GeoMx 가중치', 0, 1, 1, ''],
  induction: ['CXCR5 → LT 유도', 0, 1, 1, ''],
  tnf: ['TNF 지지', 0, 1, 0.1, '×'],
  localExtra: ['CXCL13 추가분 국소화', 0, 1, 1, ''],
  hetero: ['FRC 분비 이질성', 0, 1, 1, ''],
  mechanism: ['기질 상태 모형 v3', 0, 1, 1, ''],
  entry: ['HEV 세포 유입', 0, 3, 0.1, '×'],
  clec: ['CLEC-2 이완', 0, 1.3, 0.1, '×'],
  taxis: ['주화성', 0, 2, 0.1, '×'],
  dp: ['압력 차', 0, 35, 1, 'mPa'],
  mu: ['점도', 0.6, 2.4, 0.1, 'mPa·s'],
  k: ['조직 투과도', 1, 16, 1, 'µm²'],
  diff: ['분자 확산', 0, 2, 0.1, '×'],
  noise: ['브라운 운동', 0, 2, 0.1, '×'],

  elastic: ['그물망·피막 변형', 0, 1.5, 0.1, '×'],
  guidance: ['FRC 방향 유도', 0, 2, 0.1, '×'],
  egress: ['림프동 유출', 0, 3, 0.1, '×'],
  ackr: ['ACKR4 제거', 0, 2, 0.1, '×'],
  cap: ['DC 동시 접촉 용량', 1, 6, 1, '개'],
  adh: ['세포 간 부착', 0, 1, 0.05, ''],
  source: ['분비량', 0, 2, 0.1, '×'],
}
export function validate(cfg) {
  const out = { ...defaults }
  for (const key of Object.keys(defaults)) {
    if (!(key in cfg)) continue
    const v = cfg[key],
      p = parameters[key]
    if (
      p
        ? !Number.isFinite(v) || v < p[1] || v > p[2] || (p[3] === 1 && !Number.isInteger(v))
        : !Number.isInteger(v) || v < 1 || v > (key === 'n' ? 10000 : 4294967295)
    )
      throw Error('설정 범위 오류 · ' + key)
    out[key] = v
  }
  return out
}
export function readInput(text) {
  const data = text.trim()
  if (data.startsWith('{')) {
    const json = JSON.parse(data)
    if (json.version !== 4 || !json.config) throw Error('마우스 v4 설정 JSON 형식이 필요합니다.')
    return { cfg: validate(json.config), custom: json.initialCells ? check(json.initialCells) : null }
  }
  const [header, ...rows] = data.split(/\r?\n/)
  const keys = header.split(',').map((x) => x.trim()),
    cols = ['type', 'x_um', 'y_um', 'z_um'].map((k) => keys.indexOf(k))
  if (cols.includes(-1)) throw Error('CSV 열 이름을 확인하세요. type, x_um, y_um, z_um')
  const cells = rows.map((row) => {
    const values = row.split(',').map((x) => x.trim()),
      [t, x, y, z] = cols.map((k) => values[k])
    return { t: codes.indexOf(t), x: x ? +x : NaN, y: y ? +y : NaN, z: z ? +z : NaN }
  })
  return { custom: check(cells) }
}
function check(cells) {
  if (!Array.isArray(cells) || cells.length < 1 || cells.length > 10000)
    throw Error('세포는 1~10,000개 사이여야 합니다.')
  return cells.map(({ t, x, y, z }, i) => {
    if (
      !Number.isInteger(t) ||
      t < 0 ||
      t >= codes.length ||
      ![x, y, z].every(Number.isFinite) ||
      radius2(x, y, z) > 0.966001
    )
      throw Error('세포 ' + (i + 1) + '의 유형 또는 좌표 오류입니다. 피막 안쪽 좌표를 사용하세요.')
    return { t, x, y, z }
  })
}
export function snapshot(sim) {
  const cols = [
    'id',
    'type',
    'x_um',
    'y_um',
    'z_um',
    'time_s',
    'region',
    'speed_um_min',
    'path_um',
    'CCL21_nM',
    'CXCL13_nM',
    'IL6_nM',
    'CCL19_nM',
    ...signalNames.map((x) => x + '_index'),
    ...genes.map((g, i) => g + '_score'),
    'birth_s',
    'scale',
    'world_x_um',
    'world_y_um',
    'world_z_um',
    'strain',
    'tension',
    'mechanosensing',
    'support',
    'clec',
    'tone',
    'TRC_hi',
    'TRC_lo',
    'MRC',
    'FDC',
    'LT_proxy',
    'TNF_proxy',
    'effective_CXCL13_source_index',
    'cohort_tag',
    'effector_IFNg',
    'partner_id',
    'duration_s',
    'CD40',
    'IL21',
    'ICOS',
    'cohelp',
    'IL7R_or_BAFFR',
    'survival_support',
    'CCR7_multiplier',
    'CXCR5_multiplier',
    'contact_LT',
    ...['Il7', 'Tnfsf13b', 'Ch25h', 'Cyp7b1', 'Hsd3b7', 'Vegfa', 'Vegfc'].map((g) => 'profile_' + g),
  ]
  return [
    cols.join(','),
    ...sim.cells.map((c) =>
      [
        c.uid + 1,
        codes[c.t],
        c.x,
        c.y,
        c.z,
        sim.time,
        zones[c.reg],
        c.speed * 60,
        c.path,
        ...c.ligand,
        ...c.signal,

        ...c.rna,
        c.birth,
        sim.scale,
        c.x * sim.scale,
        c.y * sim.scale,
        c.z * sim.scale,
        c.strain,
        c.tension,
        c.yap,
        c.focus,
        c.clec,
        c.tone,
        ...(c.t === 5 ? [...c.w, c.lt, c.tnf, c.rna[4] * c.multiplier] : Array(7).fill(null)),
        c.tag,
        +c.effector,
        c.partner ? c.partner.uid + 1 : null,
        c.duration,
        c.cd40,
        c.il21,
        c.icos,
        c.help,
        c.support,
        c.bcl,
        c.c7,
        c.x5,
        c.directLT,
        ...(c.marker || Array(7).fill(null)),
      ]
        .map((v) => (typeof v === 'number' ? +v.toFixed(6) : v))
        .join(','),
    ),
  ].join('\n')
}
export function asCSV(rows) {
  return [Object.keys(rows[0]).join(','), ...rows.map((r) => Object.values(r).join(','))].join('\n')
}
export const formatTime = (t) =>
  [Math.floor(t / 3600), Math.floor((t % 3600) / 60), Math.floor(t % 60)]
    .map((a) => String(a).padStart(2, '0'))
    .join(':')
