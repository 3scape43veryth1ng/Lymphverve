import { balanceDashboard } from '../v11/ui.js'
import { mobilityTable } from './kinetics.js'
import { pairs } from './pair.js'
import { $, esc, jsonOut, go, save, toast } from '../atlas/utils.js'
import { csv } from '../atlas/data.js'
import { predict } from './predict.js'
import { SignalRegistry } from './registry.js'
import { population, condition } from './spatial.js'
import example from './examples/extension.json' with { type: 'json' }
import pbs from '../atlas/examples/visium_pbs.csv'
const val = (x, n = 3) => (Number.isFinite(x) ? x.toFixed(n) : '—')
const table = (header, rows) =>
  '<table><thead><tr>' +
  header.map((c) => '<th>' + c + '</th>').join('') +
  '</tr></thead><tbody>' +
  rows.map((row) => '<tr>' + row.map((c) => '<td>' + c + '</td>').join('') + '</tr>').join('') +
  '</tbody></table>'
const activeNames = {
  included: 'Active',
  'outside-tissue': 'Other tissue',
  'exploration-only': 'Exploratory only',
  'no-antigen': 'No antigen',
}
const matches = (row, q) => row.join(' ').toLowerCase().includes(q.toLowerCase().trim())
const number = (k) => +$(k + '10').value
export function dashboard({ send, run, scene, scale }) {
  let current,
    trace,
    ext = {},
    spatial,
    ref = {},
    fit,
    activeFit,
    draft = {},
    committed = {},
    results = [],
    files = []
  const builtIn = JSON.parse($('model10').textContent)
  const md = JSON.parse($('md10').textContent)
  let mobile = md ? mobilityTable(md) : {}
  function mobilityLabel() {
    $('proteinCount10').textContent =
      'OpenMM summaries  ' + Object.keys(mobile).length + ' structures · mapped pathways only'
    $('mobility10').disabled = !Object.keys(mobile).length
  }
  mobilityLabel()
  for (const id of ['organizer10', 'mobility10'])
    $(id).onchange = () => {
      if ($(id).checked) $('evidence10').value = 'explore'
    }
  const study = JSON.parse($('seeds10').textContent)
  const rows = study?.rows ?? []
  const balance = balanceDashboard()
  if (rows.length)
    $('archiveTitle11').textContent =
      'Crossed seed experiment · ' + (study.config?.homeostasis ? 'open boundaries' : 'legacy v10')
  pairs(rows)
  $('pairsCSV10').hidden = !rows.length
  const candidates = JSON.parse($('candidates10').textContent) || []
  let subset = []
  function search() {
    const mode = $('filter10').value
    const query = $('candidate10').value
    subset = candidates.filter(
      (r) => (mode === 'all' || (r[3] && r[4] && (mode === 'rna' || r[5]))) && matches(r, query),
    )
    $('candidateSave10').disabled = !subset.length
    $('candidateNote10').textContent = candidates.length
      ? 'Of  ' +
        candidates.length.toLocaleString() +
        ' candidates,  ' +
        subset.length.toLocaleString() +
        ' matched · first 50 shown · inactive by default'
      : 'Run prepare.py --catalog and rebuild to display candidates.'
    $('candidateRows10').innerHTML = table(
      [
        'Ligand',
        'Receptor',
        'Pathway',
        'Source types',
        'Target types',
        'Complex match',
        'Pathways',
      ],
      subset
        .slice(0, 50)
        .map((r) => [
          ...r.slice(0, 5).map(esc),
          r[5] ? 'Yes' : '—',
          r[7] ? r[7].split('|').length : 0,
        ]),
    )
  }
  $('candidate10').oninput = search
  $('filter10').onchange = search
  $('candidateSave10').onclick = () =>
    save(
      'candidate-review.csv',
      csv([
        [
          'ligand',
          'receptor',
          'pathway',
          'sender',
          'receiver',
          'consensus',
          'evidence',
          'reactome',
        ],
        ...subset,
      ]),
    )
  search()
  $('study10').innerHTML = rows.length
    ? '<div class="scroll10">' +
      table(
        [
          'FRC',
          'Placement',
          'Motion',
          'Whole (min)',
          'Tissue (min)',
          'Peak tissue (min)',
          'FDC-like',
          'Speed (µm/min)',
        ],
        rows.map((r) => [r.F, r.P, r.M, r.all, r.tissue, r.peak, r.fdc, val(r.speed, 2)]),
      ) +
      '</div>'
    : 'Rebuild with the crossed experiment results to display them here.'
  $('archive8').closest('label').hidden = true
  const settings = [
    ['release', 'VEGFA release', 1, 2],
    ['ifng', 'IFN-γ release', 1, 2],
    ['sense', 'CXCR5 sensitivity', 1, 2],
    ['ccr', 'CCR7 sensitivity', 1, 2],
    ['pnad', 'HEV · CD62L / PNAd', 1, 1],
    ['s1pr1', 'S1PR1 sensitivity', 1, 2],
    ['antigen', 'Antigen · exploratory', 0, 1],
  ]
  for (const [key, name, x, max] of settings) {
    const el = document.createElement('label')
    el.innerHTML =
      name +
      '<output></output><input type="range" min="0" max="' +
      max +
      '" step=".05" value="' +
      x +
      '" id="' +
      key +
      '10">'
    const box = el.querySelector('input')
    box.oninput = () => {
      el.querySelector('output').textContent = (+box.value).toFixed(2) + ' ×'
    }
    box.oninput()
    $('tune10').append(el)
  }
  $('traffic11').onchange = () => {
    const legacy = $('traffic11').value === 'legacy'
    $('pnad10').disabled = legacy
    $('help11').textContent = legacy
      ? 'Legacy applies a 97.0299% volume floor and retains S1P-independent exit.'
      : 'Open boundaries include waiting pockets, flow capture and elastic volume without a hard floor.'
  }
  $('antigen10').addEventListener('input', () => {
    if (number('antigen')) $('evidence10').value = 'explore'
  })
  $('evidence10').onchange = () => {
    if ($('evidence10').value === 'baseline') {
      $('organizer10').checked = $('mobility10').checked = false
      $('antigen10').value = 0
      $('antigen10').oninput()
    }
  }
  $('place10').disabled = true
  $('frc10').onchange = () => ($('place10').disabled = !number('frc'))
  const reset = () => {
    ext = {}
    ref = {}
    spatial = null
    fit = null
    files = []
    mobile = md ? mobilityTable(md) : {}
    $('mobility10').checked = false
    mobilityLabel()
    $('files10').textContent = ''
    $('learned10').checked = false
  }
  $('clear10').onclick = reset
  $('sample10').onclick = () => jsonOut('reaction-example.json', example)
  $('file10').onchange = async (e) => {
    try {
      for (const f of e.target.files) {
        const d = JSON.parse(await f.text())
        if (Array.isArray(d)) {
          mobile = mobilityTable(d)
          mobilityLabel()
        } else if (d.rules) {
          const next = {
            signals: [...(ext.signals ?? []), ...(d.signals ?? [])],
            rules: [...(ext.rules ?? []), ...d.rules],
            evidence: { ...ext.evidence, ...d.evidence },
          }
          new SignalRegistry(next, { evidence: 'explore', antigen: 1 })
          ext = next
          $('evidence10').value = 'explore'
        } else if (d.spots) {
          condition(d)
          if (d.kind !== 'individual')
            throw Error('Individual mode requires an individual dataset.')
          spatial = d
          $('space10').value = 'individual'
        } else if (d.ref) {
          for (const values of Object.values(d.ref))
            for (const v of Object.values(values))
              if (!Number.isFinite(v) || v < 0) throw Error('Invalid expression prior')
          ref = d.ref
        } else if (
          d.rows &&
          d.features &&
          d.types &&
          ['paired', 'cross-sectional'].includes(d.mode)
        ) {
          if (
            !Array.isArray(d.rows) ||
            !d.rows.every(
              (r) =>
                Array.isArray(r) &&
                typeof r[0] === 'string' &&
                r.length === d.features.length + 3 &&
                r.slice(1).every(Number.isFinite),
            )
          )
            throw Error('Malformed RNA coefficients')
          fit = d
        } else throw Error('Unknown file format.')
        files.push(f.name)
        $('files10').textContent = files.join(' · ')
      }
      $('error10').textContent = ''
    } catch (err) {
      $('error10').textContent = err.message
    }
    e.target.value = ''
  }
  const inspect = () => {
    if (scene.focus && current?.audit)
      send('inspect', { uid: scene.focus, wall: $('target10').value })
  }
  $('target10').onchange = inspect
  $('open10').onclick = () => {
    go('net10')
    inspect()
  }
  $('back10').onclick = () => go('organ')
  $('run10').onclick = () => run()
  function configure(cfg, restart) {
    try {
      if (restart) return committed
      const space = $('space10').value
      cfg.anatomicalStart = space === 'anatomical'
      const data =
        cfg.anatomicalStart || space === 'emergence'
          ? null
          : space === 'pbs'
            ? population(pbs)
            : spatial
      if (space === 'individual' && !data) throw Error('Choose an individual dataset.')
      if (data) cfg.length = data.length
      cfg.assayBoth = true
      cfg.homeostasis = $('traffic11').value === 'open'
      if (cfg.homeostasis) cfg.pnad = number('pnad')
      cfg.mode = data ? 'twin' : 'emergence'
      cfg.evidence = $('evidence10').value
      cfg.release = { VEGFA: number('release'), IFNG: number('ifng') }
      cfg.sensitivity = { Cxcr5: number('sense'), Ccr7: number('ccr'), S1pr1: number('s1pr1') }
      cfg.period = number('period')
      if ($('organizer10').checked) cfg.historyLT = true
      if ($('mobility10').checked) cfg.mobility = mobile
      cfg.antigen = number('antigen')
      if (!$('motion10').reportValidity()) throw Error('Check the motion seed.')
      if (number('frc')) {
        if (data && data.length !== 252) throw Error('Crossed seeds require the 252 µm scale.')
        Object.assign(cfg, {
          bankF: number('frc'),
          bankP: number('place'),
          trial: 'matched',
          seed: 301,
          length: 252,
          init: 'access',
        })
      }
      cfg.motionSeed = number('motion') || cfg.seed
      $('length8').value = cfg.length
      $('init8').value = cfg.init
      $('seed8').value = cfg.seed
      $('error10').textContent = ''
      $('target10').value = 'cell'
      if ($('learned10').checked && (fit?.mode !== 'paired' || cfg.evidence !== 'explore'))
        throw Error('Feedback requires exploratory mode and a model trained on paired time points.')
      draft = { extension: ext, spatial: data, ref, forecast: $('learned10').checked ? fit : null }
      activeFit = fit ?? builtIn
      committed = draft
      current = null
      return committed
    } catch (err) {
      $('error10').textContent = err.message
      toast(err.message, true)
      return null
    }
  }
  function field(frame) {
    const n = frame.fieldNames?.indexOf($('field10').value)
    frame.signalField = n >= 4 ? frame.extraFields[n - 4] : frame.fields[2 + Math.max(0, n ?? 0)]
  }
  $('field10').onchange = () => {
    if (!current) return
    field(current)
    document.querySelector('[data-paint=signal]').click()
    scale()
  }
  function audit() {
    const q = $('find10').value
    const list = current?.audit ?? []
    $('audit10').innerHTML = table(
      ['Reaction', 'Status', 'Target', 'Evidence tissue', 'Source'],
      list
        .filter((r) => matches([r.id, r.context.note, r.context.tissue, ...r.targets], q))
        .map((r) => {
          const e = r.context,
            d = e.doi
          const link =
            d && /^10\.[0-9]+\/[a-z0-9._/-]+$/i.test(d)
              ? '<a href="https://doi.org/' +
                esc(d) +
                '" rel="noreferrer" target="_blank">' +
                esc(e.note) +
                ' ↗</a>'
              : esc(e.note)
          return [esc(r.id), activeNames[r.status], esc(r.targets.join(', ')), esc(e.tissue), link]
        }),
    )
  }
  function geneList() {
    const q = $('gene10').value
    const genes = results.filter((r) => matches([r.gene], q)).slice(0, 50)
    $('pred10').innerHTML = genes.length
      ? table(
          ['Gene', 'Est. log1p(CP10K)', 'Test RMSE'],
          genes.map((r) => [esc(r.gene), val(r.estimate), val(r.rmse)]),
        )
      : ''
    $('exportRNA10').disabled = !results.length
  }
  $('find10').oninput = audit
  $('gene10').oninput = geneList
  $('exportRNA10').onclick = () =>
    save(
      'rna-' + trace.uid + '-' + trace.clock + '.csv',
      csv([
        ['uid', 'time_s', 'mode', 'lead_s', 'gene', 'log1p_CP10K', 'heldout_RMSE'],
        ...results.map((r) => [
          trace.uid,
          trace.clock,
          activeFit.mode,
          activeFit.seconds,
          r.gene,
          r.estimate,
          r.rmse,
        ]),
      ]),
    )
  function renderTrace(t) {
    if (!t || $('net10').hidden) return
    trace = t
    $('which10').textContent = t.type + ' · ' + (t.uid > 0 ? 'ID ' + t.uid : 'Voxel  ' + t.voxel)
    $('tissue10').textContent =
      'Cell ' +
      t.selected +
      ' · distance ' +
      val(t.distance, 1) +
      ' µm · ' +
      t.clock +
      ' s · endothelium uses voxel-scale patches.'
    $('trace10').innerHTML = table(
      [
        'Input',
        'Possible sources',
        'Receptor',
        'Local input',
        'Surface fraction',
        'Occupancy',
        'Response',
        'Output',
      ],
      t.reactions.map((r) => [
        esc(r.ligand),
        esc(r.sources.join(' · ') || 'External / force'),
        esc(r.receptor),
        val(r.input),
        val(r.available),
        val(r.occupied),
        val(r.response) + '<i><b style="width:' + Math.min(100, r.response * 100) + '%"></b></i>',
        esc(
          Object.entries(r.effects)
            .map(([k, v]) => k + (v > 0 ? ' ↑' : ' ↓'))
            .join(' · '),
        ),
      ]),
    )
    $('program10').innerHTML = Object.entries(t.state)
      .filter(([, v]) => Math.abs(v) > 0.00001)
      .map(([k, v]) => '<span>' + esc(k) + ' <b>' + val(v) + '</b></span>')
      .join('')
    try {
      results = predict(activeFit, t).sort((a, b) => b.estimate - a.estimate)
      $('fit10').textContent = !results.length
        ? 'No trained model for this cell type.'
        : (activeFit.mode === 'paired'
            ? activeFit.seconds + ' s forecast'
            : 'Cross-sectional RNA fit · temporal prediction untested') +
          ' · ' +
          results.length.toLocaleString() +
          ' genes · top 50 shown. Search covers all genes. Test errors use RNA proxies.'
    } catch (err) {
      results = []
      $('fit10').textContent = err.message
    }
    geneList()
  }
  function show(f) {
    if (!f.audit) {
      current = null
      return
    }
    const fresh =
      !current ||
      current.fieldNames.join() !== f.fieldNames.join() ||
      current.audit.length !== f.audit.length ||
      f.time <= current.time
    current = f
    balance(f)
    if (fresh) {
      const key = $('field10').value
      $('field10').replaceChildren(...f.fieldNames.map((k) => new Option(k, k)))
      $('field10').value = f.fieldNames.includes(key) ? key : 'VEGFC'
      audit()
    }
    field(f)
    const m = f.stat
    const included = f.audit.filter((r) => r.status === 'included').length
    $('context10').textContent =
      f.label +
      '　/　' +
      (f.cfg.evidence === 'explore' ? 'Exploratory' : 'Baseline') +
      '　/　' +
      f.time +
      ' s / 　' +
      f.fieldNames.length +
      ' fields / 　' +
      included +
      ' reactions'
    $('overview10').textContent =
      f.label + ' · ' + included + ' rules · conductance  ' + val(m.relative_conductance, 3) + '×'
    $('metrics10').innerHTML = [
      ['LEC · PROX1', m.LEC_Prox1],
      ['LEC density ×', m.LEC_density],
      ['Diameter ×', m.LEC_diameter],
      ['Permeability ×', m.LEC_permeability],
      ['Outflow µm³/s', m.outflow],
    ]
      .map(([k, v]) => '<div>' + k + '<b>' + val(v, k.startsWith('Outflow') ? 1 : 4) + '</b></div>')
      .join('')
    renderTrace(f.trace)
  }
  document.querySelector('[data-tab=net10]').addEventListener('click', () => {
    if (current) {
      renderTrace(current.trace)
      inspect()
    }
  })
  function download() {
    if (current)
      jsonOut('network-' + current.time + '.json', {
        version: current.cfg.homeostasis ? 11 : 10,
        config: current.cfg,
        ...committed,
        trace:
          trace?.clock === current.time && trace?.selected === scene.focus ? trace : current.trace,
        audit: current.audit,
        stats: current.stat,
        lecColumns: ['voxel', 'Prox1', 'density', 'diameter', 'permeability'],
        lec: current.lec,
      })
  }
  $('download10').onclick = download
  return { configure, show, inspect, renderTrace, download }
}
