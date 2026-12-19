import {
  parseText,
  detect,
  loadTable,
  isSpatial,
  kinds,
  normNames,
  roleNames,
  roles,
  colors,
  readFile,
  defaultGenes,
  csv,
  roleOf,
} from './data.js'
import { reference, calibrate, defaults, ligands, subtypes } from './integrate.js'
import {
  $,
  $$,
  esc,
  format,
  pct,
  go,
  unitName,
  title,
  options,
  toast,
  save,
  jsonOut,
  table,
  regionFocus,
} from './utils.js'
import provenance from './provenance.json' with { type: 'json' }
const specs = {
  sc_mouse: {
    name: 'Lopez · scRNA',
    kind: 'sc',
    norm: 'counts',
    tag: 'Control · MS=False',
    unit: 'native',
  },
  rodda: {
    name: 'Rodda · FRC',
    kind: 'atlas',
    norm: 'relative',
    tag: 'GSE112903 · 9 stromal types',
    unit: 'native',
  },
  visium_pbs: {
    name: 'Visium · PBS',
    kind: 'spot',
    norm: 'counts',
    tag: 'GSE173778 · control section',
    unit: 'px',
  },
  xenium_A: {
    name: 'Xenium · A',
    kind: 'cell',
    norm: 'none',
    tag: 'Day 42 after immunization · comparison only',
    unit: 'um',
  },
}
const formIDs = ['id', 'sample', 'label', 'x', 'y', 'total', 'n']
const labels = [
  'Cell or spot ID',
  'Sample / section',
  'Cell type',
  'X coordinate',
  'Y coordinate',
  'Total counts',
  'Cell count',
]
const shortName = (n) => (n > 999 ? n.toLocaleString('en-US') : String(n))
const recNames = { bShare: 'Initial B / (B + T)', w19: 'CCL19 share of CCR7' }
const num = (v) => (Number.isFinite(v) ? v.toFixed(3) : '—')
const check = (q, msg) => {
  if (!q) throw Error(msg)
}
const eq = (a, b) => a.length === b.length && a.every((q, i) => q === b[i])
async function fingerprint(s) {
  if (!globalThis.crypto?.subtle) return null
  const h = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(s))
  return Array.from(new Uint8Array(h), (b) => b.toString(16).padStart(2, '0')).join('')
}
export async function library(context) {
  const { setSources, selectSpatial, isBusy, onComparison, viewSettings, restoreView } = context
  if (typeof __NETWORK_BUILD__ === 'undefined' || !__NETWORK_BUILD__) {
    const preTest = require('./summary.csv')
    $('preTest7').innerHTML = table(
      ['Criterion', 'Weight', 'Fixed · giant', 'Fixed · 2 h', 'Adjusted', 'Adjusted · giant'],
      parseText(preTest).rows.map(([cut, blend, n, stable, giant, share, adj, adjGiant]) => [
        pct(+cut),
        pct(+blend),
        giant + '/' + n,
        stable + '/' + n,
        pct(+adj),
        adjGiant + '/' + n,
      ]),
    )
  }
  const bytes = Uint8Array.from(atob($('sourcedata').textContent), (c) => c.charCodeAt(0))
  const builtins = await new Response(
    new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip')),
  ).json()
  let all = [],
    selected,
    serial = 0,
    latest,
    document7
  const files = new Map()
  for (const name of Object.keys(specs)) {
    if (!builtins[name]) continue
    const text = builtins[name],
      spec = specs[name],
      a = parseText(text)
    const params = { ...detect(a.header), ...spec, source: name }
    const samples = loadTable(a, params)
    files.set(name, { name, sha: await fingerprint(text), params })
    samples.forEach((d, j) => {
      d.key = name + '_' + j
      d.file = name
      if (name === 'xenium_A') {
        d.active = false
        d.fixed = true
      }
      all.push(d)
    })
  }
  selected = all[0]
  const native = all.slice()
  const profiles = () => ({
    blend: +$('blend').value / 100,
    bt: $('setBT').checked,
    frc: $('setFRC').checked,
    spatial: $('setSpatial').checked,
  })
  const runSpec = () => ({
    seed: +$('runSeed').value,
    arm: $('runArm').value,
    end: +$('runEnd').value,
  })
  const record = (d) => ({
    key: d.key,
    file: d.file,
    sha256: files.get(d.file)?.sha,
    name: d.name,
    sample: d.sample,
    kind: d.kind,
    species: d.species,
    norm: d.norm,
    unit: d.unit,
    n: d.rows.length,
    active: d.active,
    mapping: { ...d.mapping },
    source: d.source,
    fields: files.get(d.file)?.params.fields,
    genes: d.genes,
  })
  function recipe() {
    return {
      version: 'Lymphverve Atlas 7',
      run: runSpec(),
      settings: profiles(),
      sources: all.map(record),
      ...latest,
      defaults,
      provenance,
    }
  }
  function inputPreview() {
    const settings = profiles()
    $('blendVal').textContent = pct(settings.blend).replace('.0%', '%')
    latest = calibrate(all, settings)
    const { parameters: p, target, weights, btRefs, ligandRefs } = latest
    const list = Object.keys(recNames).map((k) => [
      recNames[k],
      k === 'bShare' ? btRefs.length : weights.length,
      pct(defaults[k]),
      pct(target[k]),
      pct(p[k] ?? defaults[k]),
    ])
    for (const g of ligands) {
      const tex = (v) => (v ? v.map(num).join(' · ') : '—')
      list.push([
        g,
        ligandRefs[g].length,
        tex(defaults.ligands[g]),
        tex(target.ligands[g]),
        tex((p.ligands || defaults.ligands)[g]),
      ])
    }
    $('newValues').innerHTML =
      '<div class="scroll">' +
      table(['Item', 'Datasets', 'Baseline', 'Reference mean', 'Model input'], list) +
      '</div>'
    $('limits7').textContent =
      'Stromal order is Ccl19hi TRC, Ccl19lo TRC, MRC, FDC. Missing inputs use defaults. Captured B/T ratios can differ from tissue ratios. No cell locations or follicle counts are supplied.'
    const changed =
      Object.keys(p).length > 0 &&
      (Math.abs((p.bShare ?? defaults.bShare) - defaults.bShare) > 1e-9 ||
        Math.abs((p.w19 ?? defaults.w19) - defaults.w19) > 1e-9 ||
        ligands.some((g) =>
          (p.ligands?.[g] || []).some((v, i) => Math.abs(v - defaults.ligands[g][i]) > 1e-9),
        ))
    $('jobInfo').textContent = changed
      ? 'Settings apply to the next run.'
      : 'These settings match baseline. Check selected references and weights.'
    $('run7').disabled = !changed || isBusy()
    $('run7').dataset.changed = changed ? 'yes' : 'no'
  }
  function select(id) {
    selected = all.find((q) => q.key === id) ?? all[0]
    if (!selected) return
    const d = selected
    $('nData').textContent = all.filter((v) => v.active).length + ' / ' + all.length + ' active'
    $('library').innerHTML = all
      .map(
        (z) =>
          '<div class="sourceRow ' +
          (d === z ? 'picked' : '') +
          '"><input type="checkbox" aria-label="' +
          esc(title(z)) +
          ' Integrated" ' +
          (z.active ? 'checked ' : '') +
          (z.fixed || z.species !== 'mouse' ? 'disabled' : '') +
          ' data-enable="' +
          esc(z.key) +
          '"><button data-show="' +
          esc(z.key) +
          '"><strong>' +
          esc(title(z)) +
          '</strong><span>' +
          kinds[z.kind] +
          '　·　' +
          shortName(z.rows.length) +
          ' rows · 　' +
          z.genes.length +
          ' Gene</span></button></div>',
      )
      .join('')
    for (const el of $$('[data-show]')) el.onclick = () => select(el.dataset.show)
    for (const el of $$('[data-enable]'))
      el.onchange = () => {
        const z = all.find((v) => v.key === el.dataset.enable)
        z.active = el.checked
        update()
      }
    const names = Object.keys(d.mapping)
    const counts = new Map()
    for (const r of d.rows) counts.set(r.label, (counts.get(r.label) || 0) + r.n)
    $('mapCount').textContent = names.length + ' labels'
    $('mapInfo').innerHTML =
      '<strong>' +
      esc(title(d)) +
      '</strong><p>' +
      esc(
        [
          d.tag,
          d.species === 'mouse' ? 'Mouse' : 'Other species · comparison only',
          normNames[d.norm],
          isSpatial(d) ? unitName(d.unit) : '',
          d.hasIds ? '' : 'Row ID',
        ]
          .filter(Boolean)
          .join(' · '),
      ) +
      '</p>'
    $('mapTable').innerHTML = names.length
      ? '<table><thead><tr><th>Source label</th><th>Count</th><th>Mapped type</th></tr></thead><tbody>' +
        names
          .map(
            (label, i) =>
              '<tr><td>' +
              esc(label) +
              '</td><td>' +
              shortName(counts.get(label)) +
              '</td><td><select data-role7="' +
              i +
              '" aria-label="' +
              esc(label) +
              '"></select></td></tr>',
          )
          .join('') +
        '</tbody></table>'
      : '<p class="hint7">No labels. The section viewer estimates spot RNA mixtures using markers shared with active single-cell references.</p>'
    for (const el of $$('[data-role7]')) {
      const label = names[+el.dataset.role7]
      options(el, roleNames, d.mapping[label])
      el.style.borderLeft = '4px solid ' + colors[el.value]
      el.onchange = () => {
        d.mapping[label] = el.value
        el.style.borderLeftColor = colors[el.value]
        update(false)
      }
    }
    $('use7').disabled = !isSpatial(d)
    $('dropSource').disabled = !d.file.startsWith('user')
  }
  function update(redraw = true) {
    if (redraw) select(selected?.key)
    inputPreview()
    setSources(all, reference(all))
  }
  $('use7').onclick = () => {
    selectSpatial(selected.key)
    go('slice')
    regionFocus()
  }
  $('dropSource').onclick = () => {
    if (!selected.file.startsWith('user')) return
    const id = selected.file
    all = all.filter((s) => s !== selected)
    if (!all.some((x) => x.file === id)) files.delete(id)
    selected = all[0]
    update()
  }
  $('getSource').onclick = () => {
    const f = files.get(selected.file)
    save(
      (selected.file.startsWith('user') ? 'input-' + selected.file : f.name) +
        (f.tsv ? '.tsv' : '.csv'),
      f.text ?? builtins[f.name],
    )
  }
  $('means7').onclick = () => {
    const refs = reference(all),
      markers = [...new Set(Object.values(refs).flatMap(Object.keys))]
    if (!markers.length) return toast('No active CP10K reference.', true)
    save(
      'Lymphverve-reference-CP10K.csv',
      csv([
        ['cell_type', ...markers],
        ...Object.entries(refs).map(([k, v]) => [k, ...markers.map((g) => v[g])]),
      ]),
    )
  }
  for (const key of ['blend', 'setBT', 'setFRC', 'setSpatial']) $(key).oninput = inputPreview
  $('recipe7').onclick = () => jsonOut('Lymphverve-parameters.json', recipe())
  $('run7').onclick = () => {
    try {
      check($('runSeed').reportValidity() && $('runSeed').value, 'Check the seed.')
      const doc = recipe()
      if (typeof __NETWORK_BUILD__ === 'undefined' || !__NETWORK_BUILD__)
        require('../boundary/ui.js').paired({ ...doc.run, parameters: doc.parameters, recipe: doc })
      onComparison()
      go('slice')
      regionFocus()
    } catch (e) {
      toast(e.message, true)
    }
  }
  const showMsg = (s, err = false) => {
    $('reader7').textContent = s
    $('reader7').className = err ? 'problem' : ''
  }
  options($('dKind'), kinds)
  options($('dNorm'), normNames)
  $('fields7').innerHTML = formIDs
    .map(
      (k, i) =>
        '<label id="wrap_' +
        k +
        '">' +
        labels[i] +
        '<select id="field_' +
        k +
        '"></select></label>',
    )
    .join('')
  const fields = () => Object.fromEntries(formIDs.map((k) => [k, $('field_' + k).value]))
  function refresh() {
    const kind = $('dKind').value,
      norm = $('dNorm').value,
      spatial = kind === 'cell' || kind === 'spot'
    $('unitTool').hidden = !spatial
    for (const k of ['x', 'y']) $('wrap_' + k).hidden = !spatial
    $('wrap_total').hidden = norm !== 'counts'
    $('wrap_n').hidden = kind !== 'atlas'
    $('geneList').parentElement.hidden = norm === 'none'
  }
  $('dKind').onchange = refresh
  $('dNorm').onchange = refresh
  for (const k of formIDs)
    $('field_' + k).onchange = () => {
      const used = new Set(Object.values(fields()))
      $('geneList').value = $('geneList')
        .value.split(',')
        .map((s) => s.trim())
        .filter((g) => !used.has(g))
        .join(', ')
    }
  async function openFile(f) {
    if (!f) return
    document7 = null
    $('confirm7').disabled = true
    $('fileOptions').hidden = true
    showMsg('Reading data.')
    try {
      check(!/\.(h5|h5ad|mtx|rds|zip)(\.gz)?$/i.test(f.name), 'Convert to CSV or TSV first.')
      const text = await readFile(f),
        table = parseText(text)
      const auto = detect(table.header)
      document7 = { table, text, file: f.name, sha: await fingerprint(text) }
      $('dName').value = f.name.replace(/\.(csv|txt|tsv)(\.gz)?$/i, '').slice(0, 90)
      $('dKind').value = auto.kind
      $('dNorm').value = auto.norm
      $('dSpecies').value = 'mouse'
      $('dUnit').value = auto.fields.x.toLowerCase().includes('pxl')
        ? 'px'
        : auto.fields.x.endsWith('_um')
          ? 'um'
          : 'native'
      for (const k of formIDs)
        options(
          $('field_' + k),
          Object.fromEntries(['', ...table.header].map((n) => [n, n || 'Unassigned'])),
          auto.fields[k],
        )
      $('geneList').value = auto.genes.join(', ')
      $('fileName').textContent = f.name
      $('fileCount').textContent =
        shortName(table.rows.length) + ' rows ·  ' + table.header.length + ' columns'
      $('fileOptions').hidden = false
      refresh()
      $('confirm7').disabled = false
      showMsg('Check inferred types, units and columns. The sample column separates sections.')
    } catch (e) {
      showMsg(e.message, true)
    }
  }
  for (const b of $$('[data-open="import"]'))
    b.onclick = () => {
      $('fileOptions').hidden = true
      $('confirm7').disabled = true
      $('pick7').value = ''
      document7 = null
      $('fileName').textContent = 'Choose or drop a file'
      showMsg(
        'Use one row per cell, spot or cell type. See the converter for H5AD and 10x matrices.',
      )
      $('loader7').showModal()
    }
  $('close7').onclick = () => $('loader7').close()
  $('pick7').onchange = (e) => openFile(e.target.files[0])
  $('drop7').onclick = () => $('pick7').click()
  $('drop7').onkeydown = (e) => {
    if (e.key === 'Enter' || e.key === ' ') $('pick7').click()
  }
  $('drop7').ondragover = (e) => e.preventDefault()
  $('drop7').ondrop = (e) => {
    e.preventDefault()
    openFile(e.dataTransfer.files[0])
  }
  $('sample7').onclick = () =>
    save(
      'example-cell.csv',
      csv([
        ['id', 'sample', 'cell_type', 'x_um', 'y_um'],
        ['c1', 'example', 'B cells', 5, 2],
        ['c2', 'example', 'T cells', 8, 2],
        ['c3', 'example', 'Fibroblasts', 15, 9],
        ['c4', 'example', 'B cells', 17, 0],
        ['c5', 'example', 'T cells', 21, 2],
        ['c6', 'example', 'T cells', 9, 16],
      ]),
    )
  $('confirm7').onclick = () => {
    if (!document7) return
    try {
      const params = {
        name: $('dName').value.trim() || 'Add file',
        species: $('dSpecies').value,
        unit: $('dUnit').value,
        fields: fields(),
        genes: $('geneList')
          .value.split(/[,\n]/)
          .map((g) => g.trim())
          .filter(Boolean),
        kind: $('dKind').value,
        norm: $('dNorm').value,
        source: 'local',
        tag: document7.file,
      }
      check(
        !Array.from(files.values()).some(
          (f) =>
            (document7.sha
              ? f.sha === document7.sha
              : (f.text ?? builtins[f.name]) === document7.text) &&
            JSON.stringify(f.params.fields) === JSON.stringify(params.fields) &&
            f.params.kind === params.kind,
        ),
        'File already linked.',
      )
      const added = loadTable(document7.table, params)
      const key = 'user' + ++serial
      files.set(key, {
        name: document7.file,
        text: document7.text,
        params,
        sha: document7.sha,
        tsv: document7.text.split('\n')[0].includes('\t'),
      })
      for (const [i, d] of added.entries()) {
        d.key = key + '_' + i
        d.file = key
        all.push(d)
      }
      selected = added[0]
      update()
      if (isSpatial(selected)) selectSpatial(selected.key)
      document7 = null
      $('loader7').close()
      go('sources')
      regionFocus()
      toast('Sample ' + added.length + ' added. Check labels and integration settings.')
    } catch (e) {
      showMsg(e.message, true)
    }
  }
  $('save7').onclick = () =>
    jsonOut('Lymphverve-session.json', {
      format: 'LV7-session-1',
      inputs: [...files].filter(([k]) => k.startsWith('user')),
      sources: all.map(record),
      settings: profiles(),
      run: runSpec(),
      view: viewSettings(),
    })
  $('restore7').onclick = () => {
    $('projectFile').value = ''
    $('projectFile').click()
  }
  $('projectFile').onchange = async (e) => {
    const f = e.target.files[0]
    if (!f) return
    try {
      const doc = JSON.parse(await readFile(f, true))
      check(
        doc.format === 'LV7-session-1' && Array.isArray(doc.inputs) && Array.isArray(doc.sources),
        'Expected a v7 session JSON file.',
      )
      const restored = new Map(),
        pool = native.map((z) => ({ ...z, mapping: { ...z.mapping } }))
      for (const [id, file] of doc.inputs) {
        check(
          /^user[1-9]\d{0,5}$/.test(id) && !restored.has(id) && typeof file.text === 'string',
          'Invalid input metadata.',
        )
        check(
          file.params?.source === 'local' &&
            typeof file.name === 'string' &&
            typeof file.params.tag === 'string' &&
            file.params.name.length <= 90,
          'Invalid file format.',
        )
        const sha = await fingerprint(file.text)
        check(!sha || !file.sha || sha === file.sha, 'Stored table hash mismatch.')
        loadTable(parseText(file.text), file.params).forEach((d, i) =>
          pool.push({ ...d, file: id, key: id + '_' + i }),
        )
        restored.set(id, { ...file, sha })
      }
      const set = new Set()
      const next = doc.sources.map((q) => {
        const d = pool.find((v) => v.key === q.key)
        check(
          d &&
            !set.has(d.key) &&
            eq(Object.keys(d.mapping).sort(), Object.keys(q.mapping).sort()) &&
            Object.values(q.mapping).every((k) => roles.includes(k)),
          'Check label mappings.',
        )
        check(
          !q.sha256 ||
            !files.get(d.file)?.sha ||
            d.file.startsWith('user') ||
            q.sha256 === files.get(d.file).sha,
          'Bundled reference version mismatch.',
        )
        if (d.file.startsWith('user'))
          check(
            !q.sha256 || !restored.get(d.file).sha || q.sha256 === restored.get(d.file).sha,
            'File metadata mismatch.',
          )
        set.add(d.key)
        d.mapping = { ...q.mapping }
        d.active = !!q.active && !d.fixed && d.species === 'mouse'
        return d
      })
      const { run, settings } = doc
      check(
        settings &&
          [settings.bt, settings.frc, settings.spatial].every((k) => typeof k === 'boolean') &&
          Math.abs(settings.blend * 20 - Math.round(settings.blend * 20)) < 1e-8,
        'Invalid weights.',
      )
      check(
        native.every((v) => set.has(v.key)) &&
          ['local', 'strong', 'larger'].includes(run.arm) &&
          [60, 240, 600, 1200].includes(run.end) &&
          Number.isInteger(run.seed) &&
          run.seed > 0 &&
          run.seed <= 2147483647,
        'Invalid run information.',
      )
      calibrate(next, settings)
      for (const k of [...files.keys()]) if (k.startsWith('user')) files.delete(k)
      for (const [k, v] of restored) {
        files.set(k, v)
        serial = Math.max(serial, +k.slice(4))
      }
      all = next
      selected = all.at(-1)
      $('runSeed').value = run.seed
      $('runEnd').value = run.end
      $('runArm').value = run.arm
      $('blend').value = settings.blend * 100
      $('setBT').checked = !!settings.bt
      $('setFRC').checked = !!settings.frc
      $('setSpatial').checked = !!settings.spatial
      update()
      restoreView(doc.view)
      toast('Data and settings restored. Start a run to update the history.')
    } catch (e) {
      toast(e.message, true)
    }
  }
  update()
  return { recipe }
}
