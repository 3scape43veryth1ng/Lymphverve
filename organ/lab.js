import { mobility } from './mobility.js'
import bundled from './mouse-af.json' with { type: 'json' }
import atlas from './kinases.json' with { type: 'json' }
import { readFile, csv } from '../atlas/data.js'
import { $, table, format, toast, save } from '../atlas/utils.js'
import { Dynamics, cif } from './molecule.js'
import { kinds, clamp } from './anatomy.js'
const html = `<div class="ahead"><div><h1>Mouse kinome and molecular motion</h1><p id="picked8"></p></div><button id="mBack8">Back to 3D</button></div>
<div class="two8"><div class="card">
<h2>Kinase expression · controls</h2><p>Batch means by cell type in GSE173778 mouse lymph nodes, in CP10K. The structure column indicates available mouse Cα coordinates.</p>
<div class="act"><input placeholder="Gene or UniProt ID" id="search8" aria-label="Search kinome"><label><input type="checkbox" id="only8">With structures</label><button id="kSave8">CSV</button></div>
<p id="kInfo8" class="data8"></p><div id="kinetable8"></div>
<p>Mapk1, Akt1, Lck and Syk expression scales selected simulated responses. Signaling and RNA are distinct quantities.</p><div id="rna8"></div>
</div><div class="card">
<h2>AlphaFold DB · mouse proteins</h2>
<div class="act"><select id="afSelect8" aria-label="Mouse kinases"></select><button id="simMol8" class="primary">Start motion</button><button id="mReset8">Reset</button></div>
<canvas id="mol8" aria-label="Drag to rotate the Cα structure"></canvas>
<p>Structure confidence · pLDDT　<span style="color:#518cff">≥90</span>　<span style="color:#61d5ea">≥70</span>　<span style="color:#ffda65">≥50</span>　<span style="color:#f68c42">Below 50</span>　<span style="color:#ff719b">● Probe</span></p>
<div class="act"><label>Solvent viscosity<select id="solvent8"><option value="1">1</option><option value="2.5" selected>2.5</option><option value="5">5</option><option value="10">10</option></select>mPa·s</label><label>Temperature<select id="kelvin8"><option>298</option><option selected>310</option><option>315</option></select>K</label><label>Ionic strength<select id="salt8"><option value=".05">50</option><option value=".15" selected>150</option><option value=".3">300</option></select>mM</label><label>Probe charge<select id="probe8"><option>1</option><option>0</option><option>-1</option></select></label></div>
<p class="data8" id="molStat8"></p><p id="mix8"></p><div class="act"><button id="saveMol8">Coordinates CSV</button><label>Load mouse AFDB files<input type="file" id="addModels8" accept=".cif,.gz" multiple></label></div>
<p>Drag to rotate. The overdamped Langevin demo includes bonded springs, 12–6 contacts and screened charges. Viscosity is assumed. Demo steps are uncalibrated and do not feed back into the tissue.</p></div></div>
<div class="card"><div class="split8"><h2>Intracellular diffusion</h2><button id="transitOut8">All structures CSV</button></div>
<p>The model estimates first passage from the cell center to its membrane. It converts each initial radius of gyration to an equivalent sphere. Arrival alone does not imply activation.</p>
<div class="act"><label>Time window <input type="range" id="horizon8" min="5" max="500" step="5" value="50"><output id="horizonTxt8"></output></label><span id="mobInfo8" class="data8"></span></div>
<canvas id="spread8" aria-label="Equivalent radius and membrane arrival probability"></canvas><p id="mobSummary8"></p></div>
<div class="card"><h2>AlphaFold Kinome · mouse phosphosite scores</h2>
<p>Optional kinase–substrate scores are separate from the structural models. Use organ/afk.py to convert the original table, then compare leading candidates with cellular RNA and simulated signals.</p>
<div class="act"><label>Load scores<input type="file" accept=".json,.gz" id="afk8"></label><span id="coverage8" class="data8">0 enzymes · 0 sites</span></div>
<div id="sites8" hidden><div class="act"><label>Substrate UniProt<input id="substrate8"></label><select id="site8" aria-label="Site"></select></div><div id="ranking8"></div>
<p>Source ranks are preserved. Combining scores, RNA and simulation outputs would not yield calibrated phosphorylation probabilities or rates.</p></div></div>`
export function laboratory(context) {
  $('molecular').innerHTML = html
  const proteins = new Map(bundled.map((p) => [p.uid, p]))
  const canvas = $('mol8'),
    c = canvas.getContext('2d')
  let model,
    yaw = 0.32,
    pitch = 0.26,
    drag,
    handle,
    shown = false,
    afk,
    index
  const options = () => ({
    T: +$('kelvin8').value,
    mu: +$('solvent8').value,
    salt: +$('salt8').value,
    probe: +$('probe8').value,
  })
  const refs = atlas.rows
  const rna = (row, t) => context().extRef[t]?.[row.gene.toUpperCase()] ?? row[t]
  const fmt = (v) => (Number.isFinite(v) ? v.toFixed(3) : '—')
  const rel = (row, a) =>
    row
      ? {
          Mapk1: a?.[8],
          Akt1: a?.[9],
          Syk: a?.[1] === 1 ? a[11] : null,
          Lck: a?.[1] === 0 ? a[11] : null,
        }[row.gene]
      : null
  function updateCell() {
    const { chosen: a, frame } = context()
    if (!a) return
    const t = kinds[a[1]]
    $('picked8').textContent =
      'Selected  ' + t + '-' + a[0] + ' · ' + frame.time + ' s · relative model activity.'
    $('rna8').innerHTML = table(
      ['Gene', 'Input CP10K', 'Linked signal'],
      ['Mapk1', 'Akt1', 'Lck', 'Syk'].map((name) => {
        const r = refs.find((d) => d.gene === name)
        return [name, fmt(rna(r, t)), fmt(rel(r, a))]
      }),
    )
    if (afk) ranking()
    spread()
  }
  const cloud = $('spread8')
  let marks = []
  function spread() {
    if (!shown || !model || !cloud.clientWidth) return
    const { chosen, frame } = context()
    const R = frame?.packet === 1 && chosen ? chosen[6] : null
    const ms = +$('horizon8').value
    const cfg = { ...options(), R, ms }
    const rows = [...proteins.values()].map((p) => mobility(p, cfg))
    $('horizonTxt8').textContent = ms + ' ms'
    $('mobInfo8').textContent =
      rows.length +
      ' Structures ·  ' +
      cfg.mu +
      ' mPa·s · ' +
      cfg.T +
      ' K' +
      (R
        ? '  · cell radius  ' + format(R) + ' µm'
        : '  · only diffusion coefficients in aggregate mode.')
    const w = cloud.clientWidth,
      h = cloud.clientHeight,
      dpr = Math.min(2, devicePixelRatio)
    cloud.width = w * dpr
    cloud.height = h * dpr
    const ctx = cloud.getContext('2d')
    ctx.scale(dpr, dpr)
    const ymax = R ? 1 : Math.ceil(Math.max(...rows.map((r) => r.D_um2_s)) / 10) * 10
    const xmax = Math.ceil(Math.max(...rows.map((r) => r.Rh_sphere_nm)))
    const W = w - 77,
      H = h - 59
    const X = (v) => 48 + (W * v) / xmax,
      Y = (v) => 22 + H * (1 - v / ymax)
    ctx.font = '11px Plex, sans-serif'
    ctx.fillStyle = '#9fb3c9'
    ctx.textAlign = 'right'
    for (let i = 0; i <= 4; i++) {
      const v = (i * ymax) / 4
      ctx.strokeStyle = '#26394d'
      ctx.beginPath()
      ctx.moveTo(48, Y(v))
      ctx.lineTo(w - 22, Y(v))
      ctx.stroke()
      ctx.fillText(R ? 25 * i + '%' : format(v), 42, Y(v) + 4)
    }
    ctx.textAlign = 'center'
    for (let j = 0; j <= xmax; j += Math.ceil(xmax / (W < 380 ? 4 : 9)))
      ctx.fillText(j, X(j), h - 20)
    ctx.fillText('Equivalent radius (nm)', w * 0.5, h - 5)
    ctx.textAlign = 'left'
    ctx.fillText(R ? 'Arrival probability' : 'D (µm²/s)', 48, 13)
    marks = []
    rows.sort((a, b) => +(a.uniprot === model.model.uid) - +(b.uniprot === model.model.uid))
    for (const r of rows) {
      const x = X(r.Rh_sphere_nm),
        y = Y(R ? r.probability : r.D_um2_s)
      const on = r.uniprot === model.model.uid
      marks.push([x, y, r])
      ctx.beginPath()
      ctx.arc(x, y, on ? 6 : 3, 0, Math.PI * 2)
      ctx.fillStyle = on ? '#ffbd68' : '#58dec5a1'
      ctx.fill()
      if (on) {
        ctx.fillStyle = '#ffd386'
        ctx.textAlign = x > w * 0.6 ? 'right' : 'left'
        ctx.fillText(r.gene, x + (x > w * 0.6 ? -9 : 9), y - 8)
        $('mobSummary8').textContent =
          r.gene +
          ' · ' +
          r.uniprot +
          '　D ' +
          format(r.D_um2_s) +
          ' µm²/s' +
          (R
            ? '　Mean  ' +
              format(r.meanTransit_ms) +
              ' ms　' +
              ms +
              '  ms arrival probability ' +
              format(100 * r.probability) +
              '%'
            : '') +
          '　Select a point to view the structure.'
      }
    }
    $('transitOut8').onclick = () =>
      save(
        'mouse-kinase-diffusion.csv',
        csv([
          ['cell_id', ...Object.keys(rows[0])],
          ...rows.map((r) => [R ? chosen[0] : '', ...Object.values(r)]),
        ]),
      )
  }
  $('horizon8').oninput = spread
  cloud.onclick = (e) => {
    let d = 14,
      id
    for (const [x, y, r] of marks) {
      const q = Math.hypot(x - e.offsetX, y - e.offsetY)
      if (q < d) {
        d = q
        id = r.uniprot
      }
    }
    if (id) {
      $('afSelect8').value = id
      change()
    }
  }
  new ResizeObserver(spread).observe(cloud)
  function draw() {
    if (!shown || !model || !canvas.clientWidth) return
    const w = canvas.clientWidth,
      h = canvas.clientHeight,
      d = Math.min(2, devicePixelRatio)
    if (canvas.width !== Math.round(w * d) || canvas.height !== Math.round(h * d)) {
      canvas.width = Math.round(w * d)
      canvas.height = Math.round(h * d)
    }
    c.setTransform(d, 0, 0, d, 0, 0)
    c.clearRect(0, 0, w, h)
    const A = Math.cos(yaw),
      B = Math.sin(yaw),
      C = Math.cos(pitch),
      S = Math.sin(pitch)
    const scale = (0.48 * Math.min(w, h)) / Math.max(...model.start.map((p) => Math.hypot(...p)))
    const pts = model.p.map(([x, y, z]) => {
      const u = A * x + B * z,
        t = A * z - B * x
      return [w / 2 + scale * u, h / 2 + scale * (C * y - S * t), S * y + C * t]
    })
    const lines = pts
      .slice(0, model.n - 1)
      .map((a, j) => ({ a, b: pts[j + 1], j }))
      .sort((a, b) => a.a[2] - b.a[2])
    c.lineCap = 'round'
    c.lineJoin = 'round'
    for (const { a, b, j } of lines) {
      const v = model.model.confidence[j],
        strength = clamp(0.67 + 0.011 * a[2], 0.25, 1)
      const color = v >= 90 ? '#518cff' : v >= 70 ? '#61d5ea' : v >= 50 ? '#ffda65' : '#f68c42'
      c.beginPath()
      c.moveTo(a[0], a[1])
      c.lineTo(b[0], b[1])
      c.lineWidth = clamp(scale * 2.25, 1.4, 8) + 1.5
      c.globalAlpha = 1
      c.strokeStyle = '#081626'
      c.stroke()
      c.lineWidth -= 1.5
      c.globalAlpha = strength
      c.strokeStyle = color
      c.stroke()
      c.lineWidth *= 0.29
      c.globalAlpha = strength * 0.45
      c.strokeStyle = 'white'
      c.stroke()
    }
    c.globalAlpha = 1
    const probe = pts.at(-1)
    c.fillStyle = '#ff719b'
    c.beginPath()
    c.arc(probe[0], probe[1], 4, 0, 2 * Math.PI)
    c.fill()
    const z = model.stats(options())
    const { frame, chosen } = context()
    $('mix8').textContent =
      frame?.packet === 1 && chosen
        ? 'Cell radius  ' +
          format(chosen[6]) +
          '  µm · free diffusion from center to surface  ' +
          ((chosen[6] ** 2 / (6 * z.D_um2_s)) * 1000).toFixed(1) +
          '  ms · binding and obstacles omitted.'
        : 'No intracellular time for aggregate particles.'
    c.fillStyle = '#e3efff'
    c.font = '12px Plex, monospace'
    c.fillText(model.model.name + '   ' + model.model.uid + '   ' + model.n + ' aa', 15, 24)
    $('molStat8').textContent =
      format(z.steps) +
      ' steps · Rg ' +
      format(z.Rg_A) +
      '  Å · centered displacement  ' +
      format(z.centered_RMS_A) +
      '  Å · sphere D  ' +
      format(z.D_um2_s) +
      ' µm²/s'
  }
  function stop() {
    clearTimeout(handle)
    handle = null
    $('simMol8').textContent = 'Start motion'
  }
  function tick() {
    if (!shown) return stop()
    const cfg = options()
    for (let j = 0; j < 3; j++) model.step(cfg)
    draw()
    handle = setTimeout(tick, 50)
  }
  $('simMol8').onclick = () => {
    if (handle) return stop()
    $('simMol8').textContent = 'Pause'
    tick()
  }
  const change = () => {
    stop()
    model = new Dynamics(proteins.get($('afSelect8').value))
    draw()
    spread()
  }
  function list(id) {
    $('afSelect8').replaceChildren(
      ...[...proteins.values()]
        .sort((a, b) => a.name.localeCompare(b.name))
        .map((p) => new Option(p.name + ' · ' + p.uid, p.uid)),
    )
    $('afSelect8').value = id
  }
  const pathways = $('pathways10') && JSON.parse($('pathways10').textContent)
  function render() {
    const q = $('search8').value.toLowerCase()
    const filtered = refs.filter(
      (r) =>
        (!$('only8').checked || proteins.has(r.accession)) &&
        [r.accession, r.gene, r.name, r.family, ...(pathways?.[r.accession] ?? [])].some((k) =>
          k.toLowerCase().includes(q),
        ),
    )
    $('kInfo8').textContent =
      'All ' +
      refs.length +
      '  · RNA  ' +
      atlas.info.matched +
      '  · structures  ' +
      proteins.size +
      '  · matches  ' +
      filtered.length
    $('kinetable8').innerHTML = table(
      ['Gene', 'UniProt', 'B', 'T', 'DC', ...(pathways ? ['Reactome'] : []), 'Structure'],
      filtered.map((r) => [
        r.gene,
        r.accession,
        fmt(r.B),
        fmt(r.T),
        fmt(r.DC),
        ...(pathways ? [pathways[r.accession]?.length || '—'] : []),
        proteins.has(r.accession) ? 'Open' : '—',
      ]),
    )
    for (const [i, tr] of [...$('kinetable8').querySelectorAll('tbody tr')].entries()) {
      const id = filtered[i].accession
      if (pathways?.[id]?.length) {
        const cell = tr.children[5]
        const detail = document.createElement('details')
        const summary = document.createElement('summary')
        summary.textContent = cell.textContent + ''
        detail.append(summary)
        for (const name of pathways[id]) {
          const a = document.createElement('a')
          a.href = 'https://reactome.org/content/detail/' + encodeURIComponent(name)
          a.textContent = name
          a.rel = 'noreferrer'
          a.target = '_blank'
          a.style.display = 'block'
          detail.append(a)
        }
        cell.replaceChildren(detail)
      }
      if (!proteins.has(id)) continue
      const b = document.createElement('button')
      b.textContent = 'Open'
      b.onclick = () => {
        $('afSelect8').value = id
        change()
      }
      tr.lastChild.replaceChildren(b)
    }
    $('kinetable8').scrollTop = 0
    $('kSave8').onclick = () =>
      save(
        'mouse-kinome.csv',
        csv([
          ['gene', 'UniProt', 'family', 'B', 'T', 'DC', 'structure'],
          ...filtered.map((r) => [
            r.gene,
            r.accession,
            r.family,
            r.B,
            r.T,
            r.DC,
            +proteins.has(r.accession),
          ]),
        ]),
      )
  }
  $('mBack8').onclick = () => document.querySelector('[data-tab=organ]').click()
  $('search8').oninput = $('only8').onchange = render
  $('afSelect8').onchange = $('mReset8').onclick = change
  $('saveMol8').onclick = () =>
    save(
      model.model.uid + '-' + model.ticks + '.csv',
      csv([
        ['pos', 'residue', 'x_A', 'y_A', 'z_A', 'pLDDT'],
        ...model.p.map((q, j) => [
          j + 1,
          model.model.seq[j] || 'probe',
          ...q,
          model.model.confidence[j] ?? '',
        ]),
      ]),
    )
  for (const key of ['solvent8', 'kelvin8', 'salt8', 'probe8'])
    $(key).onchange = () => {
      draw()
      spread()
    }
  canvas.onpointerdown = (e) => {
    canvas.setPointerCapture(e.pointerId)
    drag = [e.offsetX, e.offsetY, yaw, pitch]
  }
  canvas.onpointermove = (e) => {
    if (drag) {
      yaw = drag[2] + (e.offsetX - drag[0]) * 0.012
      pitch = drag[3] + (e.offsetY - drag[1]) * 0.012
      draw()
    }
  }
  canvas.onpointerup = canvas.onpointercancel = () => (drag = null)
  new ResizeObserver(draw).observe(canvas)
  $('addModels8').onchange = async (e) => {
    let accepted = 0,
      bad = 0,
      id
    for (const f of e.target.files)
      try {
        const p = cif(await readFile(f), refs)
        proteins.set(p.uid, p)
        id = p.uid
        accepted++
      } catch {
        bad++
      }
    if (accepted) {
      list(id)
      render()
      change()
    }
    toast('Mouse structures  ' + accepted + ' loaded ·  ' + bad + ' invalid formats or IDs', !!bad)
    e.target.value = ''
  }
  function ranking() {
    const site = afk.sites[+$('site8').value]
    if (!site || !$('site8').value) {
      $('ranking8').textContent = 'No matching substrate.'
      return
    }
    const { chosen: a } = context(),
      t = kinds[a?.[1]]
    $('ranking8').innerHTML = table(
      ['Candidate', 'UniProt', 'Raw score', 'CP10K · ' + t, 'Related signal'],
      site[3].map(([i, score]) => {
        const [id, name] = afk.kinases[i],
          r = refs.find((q) => q.accession === id)
        return [name, id, format(score), r ? fmt(rna(r, t)) : '—', fmt(rel(r, a))]
      }),
    )
  }
  function sites() {
    const rows = index.get($('substrate8').value.trim().toUpperCase()) || []
    $('site8').replaceChildren(
      ...rows.map((i) => new Option(afk.sites[i][1] + ' · ' + afk.sites[i][2], i)),
    )
    ranking()
  }
  $('substrate8').oninput = sites
  $('site8').onchange = ranking
  $('afk8').onchange = async (e) => {
    try {
      const data = JSON.parse(await readFile(e.target.files[0]))
      if (
        data.format !== 'mouse-afk-v1' ||
        data.taxid !== 10090 ||
        data.kinases?.length !== 338 ||
        data.sites?.length !== 146251 ||
        data.sha256?.['afk_phosphosite_kinase_prediction_score.csv'] !==
          'e85f285cd1f1b5a90a6877151d3a9346ddc027f73a4e43ecbf3b24056c97f4c0'
      )
        throw Error('Supply the mouse table verified by afk.py.')
      const by = new Map()
      data.sites.forEach(([id, site, tier, ranks], j) => {
        if (
          typeof id !== 'string' ||
          !site ||
          !ranks.length ||
          ranks.some(([i, x]) => !Number.isInteger(i) || !data.kinases[i] || !Number.isFinite(x))
        )
          throw Error('Invalid site information')
        if (!by.has(id)) by.set(id, [])
        by.get(id).push(j)
      })
      afk = data
      index = by
      $('sites8').hidden = false
      $('coverage8').textContent = '338 enzymes · 146,251 sites · top per site  ' + afk.keep + ''
      $('substrate8').value = afk.sites[0][0]
      sites()
    } catch (error) {
      toast(error.message, true)
    }
  }
  list(proteins.has('P63085') ? 'P63085' : bundled[0].uid)
  return (active) => {
    shown = active
    if (!active) return stop()
    if (!model) {
      render()
      change()
    }
    updateCell()
    draw()
  }
}
