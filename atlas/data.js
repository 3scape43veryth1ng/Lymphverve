// Input contract: one observation per row. Coordinates never enter the simulation parameters.
export const roleNames = {
  B: 'B cells',
  T: 'T cells',
  DC: 'DC',
  Mac: 'Monocytes / macrophages',
  NK: 'NK',
  FRC: 'FRC',
  high: 'Ccl19hi TRC',
  low: 'Ccl19lo TRC',
  MRC: 'MRC',
  FDC: 'FDC',
  LEC: 'LEC',
  BEC: 'BEC',
  Other: 'Other / unknown',
  Unk: 'Unclassified',
}
export const colors = {
  B: '#af91ff',
  T: '#43dcc5',
  DC: '#ffbd62',
  Mac: '#ff8078',
  NK: '#85b9ff',
  FRC: '#a3d66d',
  high: '#78b6e0',
  low: '#7890a9',
  MRC: '#e785ca',
  FDC: '#f4da63',
  LEC: '#41bcd7',
  BEC: '#e47499',
  Other: '#79869f',
  Unk: '#36475c',
  tie: '#6f82a1',
}
export const roles = Object.keys(roleNames)
export const kinds = {
  sc: 'Single-cell RNA',
  atlas: 'Cell type atlas',
  cell: 'Spatial cells',
  spot: 'Spatial spots',
}
export const normNames = {
  counts: 'Raw counts + total',
  cp: 'CP10K',
  log: 'ln(1 + CP10K)',
  relative: 'Relative expression',
  none: 'Coordinates and labels',
}
export const isSpatial = (d) => d.kind === 'cell' || d.kind === 'spot'
const own = (v, k) => Object.hasOwn(v, k)
const key = (t) =>
  String(t)
    .trim()
    .toLowerCase()
    .replace(/[ _.-]/g, '')
const aliases = {
  id: [
    'id',
    'cell_id',
    'barcode',
    'cell_barcode',
    'cellid',
    'obs_names',
    'spot_id',
    'cell',
    'barcodes',
    'spot',
  ],
  sample: ['sample', 'sample_id', 'library_id', 'orig.ident', 'donor', 'batch', 'section_id', 'slide'],
  label: [
    'cell_type',
    'celltype',
    'label',
    'annotation',
    'celltype_l2',
    'cell_types',
    'broad_cell_types',
    'class',
    'cluster',
    'predicted_cell_type',
    'cell_label',
  ],
  x: ['x', 'x_cell', 'x_centroid', 'x_um', 'xcoord', 'pxl_col_in_fullres', 'imagecol', 'centroid_x'],
  y: ['y', 'y_cell', 'y_centroid', 'y_um', 'ycoord', 'pxl_row_in_fullres', 'imagerow', 'centroid_y'],
  total: [
    'total',
    'total_counts',
    'nCount_RNA',
    'library_size',
    'nCount_Spatial',
    'nUMI',
    'total_umi',
    'n_counts',
  ],
  n: ['n_cells', 'cell_count', 'ncells', 'ncell'],
}
export function guessRole(label) {
  const k = key(label)
  if (/^(?:naive|naïve|mature|ifit3high|follicular)?b(cells?|lymphocytes?)?$/.test(k)) return 'B'
  if (/^(?:naive|naïve|gd|cd4\+?|cd8\+?)?t(cells?|lymphocytes?)?$/.test(k) || /^tregs?$/.test(k))
    return 'T'
  if (/^(?:migratory|c|p)?dcs?[12]?s?$/.test(k) || /^dendriticcells?$/.test(k)) return 'DC'
  if (/^(?:ly6high|cxcl9high)?(monocytes?|macrophages?|mon\/mac|mac)$/.test(k)) return 'Mac'
  if (/^nk(cells?)?$/.test(k)) return 'NK'
  if (/^(?:ccl19hi(?:gh)?trc|trchi|high)$/.test(k)) return 'high'
  if (/^(?:ccl19lo(?:w)?trc|trclo|low)$/.test(k)) return 'low'
  if (/^(?:fdcs?|folliculardendriticcells?)$/.test(k)) return 'FDC'
  if (/^(?:mrcs?|marginalreticularcells?)$/.test(k)) return 'MRC'
  if (/^(?:frcs?|fibroblasts?|fibroblasticreticularcells?|trc)$/.test(k)) return 'FRC'
  if (/^lecs?$/.test(k)) return 'LEC'
  if (/^becs?$/.test(k)) return 'BEC'
  return /^(unassigned|unknown|unclassified|na|)$/.test(k) ? 'Unk' : 'Other'
}
export function roleOf(d, label) {
  return own(d.mapping, label) ? d.mapping[label] : 'Unk'
}
const required = (ok, msg) => {
  if (!ok) throw Error(msg)
}
// Quote aware, supports embedded commas, line endings, escaped quotes, TSV and BOM.
export function parseText(input) {
  const s = input.replace(/^\uFEFF/, '')
  const sep = s.split(/[\r\n]/, 1)[0].includes('\t') ? '\t' : ','
  let row = [],
    value = '',
    quoted = false,
    close = false,
    rows = [],
    header
  for (let i = 0; i <= s.length; i++) {
    const c = s[i] ?? '\n'
    if (quoted) {
      if (c === '"') {
        if (s[i + 1] === '"') {
          value += '"'
          i++
        } else {
          quoted = false
          close = true
        }
      } else value += c
      continue
    }
    if (c === '"' && !value && !close) {
      quoted = true
      continue
    }
    if (c === sep || c === '\n' || c === '\r') {
      row.push(value.trim())
      value = ''
      close = false
      if (c === sep) continue
      if (c === '\r' && s[i + 1] === '\n') i++
      if (row.length !== 1 || row[0] !== '') {
        if (!header) {
          header = row
          required(header.length >= 2, 'Use CSV or TSV with at least two columns.')
          if (!header[0]) header[0] = 'id'
          const seen = new Set()
          for (const h of header) {
            required(
              h && h.length < 180 && !seen.has(h.toLowerCase()),
              'Column names must be unique and nonempty. ' + h,
            )
            seen.add(h.toLowerCase())
          }
        } else {
          required(row.length === header.length, 'Inconsistent column count on row  ' + (rows.length + 2))
          rows.push(row)
        }
      }
      row = []
    } else {
      if (close && /\s/.test(c)) continue
      required(!close, 'Check characters after a closing quote.')
      value += c
    }
  }
  required(!quoted && header && rows.length, 'Check the header, records and quotes.')
  return { header, rows }
}
export function detect(header) {
  const fields = {}
  for (const [field, names] of Object.entries(aliases)) {
    fields[field] = ''
    for (const a of names) {
      const found = header.find((x) => key(x) === key(a))
      if (found) {
        fields[field] = found
        break
      }
    }
  }
  const spatial = !!fields.x && !!fields.y
  const kind = spatial ? (fields.label ? 'cell' : 'spot') : !fields.id || fields.n ? 'atlas' : 'sc'
  const genes = defaultGenes(header, fields)
  const norm = genes.length ? (fields.total ? 'counts' : kind === 'atlas' ? 'relative' : 'cp') : 'none'
  return { fields, kind, norm, genes }
}
export function defaultGenes(header, fields) {
  const skip = new Set([...Object.values(fields), ...Object.values(aliases).flat().map(key)])
  return header.filter(
    (k) =>
      !skip.has(k) &&
      !skip.has(key(k)) &&
      !/^(?:unnamed|[xyz]$|z_cell|fov$|slide$|score$|high$|rim$|index$|age$|mouse$|tm$|gene_count|condition|species|gender|sex$|.*cluster|umap|pca|nfeature|n_genes|pct_|percent|leiden|louvain|array_|in_tissue|ag_class|.*_id$|donor|batch|group|region|tissue|layer)/i.test(
        k,
      ),
  )
}
export const upper = (g) => g.trim().toUpperCase()
export function loadTable(table, opts) {
  const { header, rows } = table
  const {
    kind,
    norm,
    fields,
    genes,
    species = 'mouse',
    unit = 'um',
    name = 'Dataset',
    source = 'local',
    tag = '',
  } = opts
  required(own(kinds, kind) && own(normNames, norm), 'Check data type and units.')
  required(
    ['mouse', 'other'].includes(species) && ['um', 'px', 'native'].includes(unit),
    'Invalid species or coordinate units.',
  )
  const spatial = isSpatial({ kind })
  const active = [
    'id',
    'sample',
    'label',
    ...(spatial ? ['x', 'y'] : []),
    ...(norm === 'counts' ? ['total'] : []),
    ...(kind === 'atlas' ? ['n'] : []),
  ]
  const col = Object.fromEntries(active.map((k) => [k, header.indexOf(fields[k])]))
  const indices = Object.values(col).filter((i) => i >= 0)
  required(new Set(indices).size === indices.length, 'Assign each column once.')
  if (spatial) required(col.x >= 0 && col.y >= 0, 'Map X and Y for spatial data.')
  if (kind !== 'spot') required(col.label >= 0, 'Map a cell type column.')
  if (norm === 'counts')
    required(col.total >= 0, 'Raw counts require library totals.')
  if (norm === 'none') required(col.label >= 0, 'Provide labels or expression values.')
  const names = norm === 'none' ? [] : genes
  required(names.length || norm === 'none', 'Select gene columns.')
  const cols = names.map((k) => header.indexOf(k))
  required(
    cols.every((i) => i >= 0 && !indices.includes(i)) && new Set(cols).size === cols.length,
    'Check gene names and duplicate selections.',
  )
  const bySample = new Map(),
    labelSet = new Set()
  for (let t = 0; t < rows.length; t++) {
    const r = rows[t],
      at = 'Row  ' + (t + 2) + ' · '
    const number = (i, signed = false) => {
      const v = r[i]
      required(
        v !== '' &&
          /^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(v) &&
          Number.isFinite(+v) &&
          (signed || +v >= 0),
        at + header[i] + ' Invalid value.',
      )
      return +v
    }
    const sample = col.sample >= 0 ? r[col.sample] : ''
    required(sample.length <= 240, at + 'Sample name too long.')
    const label = col.label >= 0 ? r[col.label] : ''
    required(col.sample < 0 || sample, at + 'Missing sample name.')
    required((col.label < 0 || label) && label.length <= 200, at + 'Missing or long label.')
    const id = col.id < 0 ? String(t + 1) : r[col.id]
    required(id, at + 'Missing ID.')
    if (!bySample.has(sample)) {
      bySample.set(sample, { sample, rows: [], ids: new Set(), labels: new Set() })
    }
    const group = bySample.get(sample)
    required(!group.ids.has(id), at + 'Duplicate ID within a sample. ' + id)
    group.ids.add(id)
    if (label) {
      group.labels.add(label)
      labelSet.add(label)
    }
    const total = col.total >= 0 ? number(col.total) : 1
    required(total > 0, at + 'Library size must be positive.')
    const n = col.n >= 0 ? number(col.n) : 1
    required(Number.isSafeInteger(n) && n > 0, at + 'n_cells must be a positive integer.')
    const values = cols.map((i) => number(i))
    if (norm === 'counts')
      required(
        Number.isSafeInteger(total) && values.every(Number.isSafeInteger),
        at + 'Raw counts and totals must be integers. Check normalization.',
      )
    if (norm === 'counts')
      required(
        values.reduce((a, b) => a + b, 0) <= total + 1e-5,
        at + 'Selected counts exceed the library total.',
      )
    const v = values.map((y) =>
      norm === 'counts' ? (y / total) * 1e4 : norm === 'log' ? Math.expm1(y) : y,
    )
    required(
      v.every((n) => Number.isFinite(n) && n <= 1e12),
      at + 'Check expression units.',
    )
    if (norm === 'cp' || norm === 'log')
      required(v.reduce((a, b) => a + b, 0) <= 10050, at + 'Check the CP10K sum.')
    group.rows.push({
      id,
      label,
      n,
      v,
      x: spatial ? number(col.x, true) : 0,
      y: spatial ? number(col.y, true) : 0,
    })
  }
  required(bySample.size <= 256, 'Over 256 samples. Check the sample column or subset.')
  required(labelSet.size <= 512, 'Over 512 labels. Check the cell type column.')
  return Array.from(bySample.values(), ({ sample, labels, rows }) => {
    const mapping = Object.fromEntries([...labels].map((k) => [k, guessRole(k)]))
    const d = {
      name: String(name),
      sample,
      source,
      tag,
      kind,
      species,
      unit,
      norm,
      genes: names,
      rows,
      mapping,
      typed: col.label >= 0,
      weighted: kind !== 'atlas' || col.n >= 0,
      active: species === 'mouse',
      hasIds: col.id >= 0,
    }
    d.index = Object.fromEntries(names.map((g, i) => [upper(g), i]))
    return d
  })
}
export function quoteCSV(x) {
  let s = String(x ?? '')
  if (typeof x === 'string' && /^[=+@\-\t\r]/.test(s)) s = "'" + s
  return /[,"\r\n]/.test(s) ? '"' + s.replaceAll('"', '""') + '"' : s
}
export function csv(rows) {
  return '\uFEFF' + rows.map((r) => r.map(quoteCSV).join(',')).join('\r\n') + '\r\n'
}
export async function readFile(file, session = false) {
  if (session && file.size > 384 * 1024 * 1024)
    throw Error('Session exceeds 384 MiB. Add files separately.')
  if (!session && file.size > 85 * 1024 * 1024)
    throw Error('For files over 85 MiB, use the converter to subset genes.')
  let stream = file.stream()
  if (!session && /\.gz$/i.test(file.name)) stream = stream.pipeThrough(new DecompressionStream('gzip'))
  const reader = stream.getReader(),
    decoder = new TextDecoder('utf-8', { fatal: true })
  let n = 0,
    s = ''
  for (;;) {
    const { value, done } = await reader.read()
    if (done) break
    n += value.length
    if (!session && n > 96 * 1024 * 1024) {
      await reader.cancel()
      throw Error('Over 96 MiB uncompressed. Split the input with the converter.')
    }
    s += decoder.decode(value, { stream: true })
  }
  return s + decoder.decode()
}
