import fs from 'node:fs'
import { credit, repository } from './v10/credit.js'
import { build } from 'esbuild'
import { gzipSync } from 'node:zlib'
const v10 = process.argv.includes('--network')
if (!v10) await import('./organ/geometry-check.js')
const study = process.argv.includes('--study')
const read = (f) => fs.readFileSync(f, 'utf8')
const bundle = async (entry) =>
  (
    await build({
      entryPoints: [entry + '.js'],
      target: 'es2022',
      write: false,
      bundle: true,
      define: { __NETWORK_BUILD__: String(v10) },
      minify: true,
      legalComments: 'none',
      loader: { '.csv': 'text' },
    })
  ).outputFiles[0].text.replace(/<\/script/gi, '<\\/script')
const fonts = [
  '@fontsource-variable/inter/files/inter-latin-wght-normal.woff2',
  '@fontsource/ibm-plex-mono/files/ibm-plex-mono-latin-500-normal.woff2',
]
const css = (
  read('boundary/ui.css') +
  read('atlas/style.css') +
  read('organ/style.css') +
  (v10 ? read('v10/style.css') + read('v11/style.css') + read('v12/style.css') : '') +
  (study ? read('study/pane.css') : '')
).replace(/FONT([01])/g, (_, n) => fs.readFileSync('node_modules/' + fonts[n]).toString('base64'))
const [js, worker, phys, circulation] = await Promise.all([
  bundle(v10 ? 'v10/app' : 'organ/ui'),
  v10 ? '' : bundle('atlas/worker'),
  bundle(v10 ? 'v10/worker' : 'organ/worker'),
  v10 ? bundle('v12/worker') : '',
])
const library = gzipSync(
  JSON.stringify(
    Object.fromEntries(
      ['sc_mouse', 'rodda', 'visium_pbs', 'xenium_A']
        .filter((f) => fs.existsSync('atlas/examples/' + f + '.csv'))
        .map((f) => [f, read('atlas/examples/' + f + '.csv')]),
    ),
  ),
).toString('base64')
let html = read('boundary/shell.html')
  .replace('Lymphverve · Follicle boundaries', 'Lymphverve · Mouse LN')
  .replace('<span>06</span>', '<span>08</span>')
  .replace(
    /<nav>[\s\S]*?<\/nav>/,
    '<nav><button class="sel" data-tab="organ">3D model</button><button data-tab="slice">2D section</button><button data-tab="sources">Data integration</button><button data-tab="molecular">Kinome</button><button data-tab="evidence8">Physics tests</button><button data-tab="lab">Comparisons</button><button data-tab="vis">Spatial RNA</button><button data-tab="study">v6 checks</button></nav>',
  )
  .replace(
    '<section id="lab">',
    () =>
      read('organ/shell.html') +
      read('atlas/shell.html')
        .replace('<section id="slice">', '<section id="slice" hidden>')
        .replace(
          '<div class="duo" id="pictures"',
          '<div id="geometry8" class="act" hidden><button id="sliceBack8" hidden></button><label><input type="checkbox" id="capsule8" checked>Capsule · SCS</label><label><input type="checkbox" id="vessels8">Vessels</label><label><input type="checkbox" id="network8">FRC links</label><span>The capsule outline shows the midplane. Lines are clipped to the section.</span></div><div class="duo" id="pictures"',
        )
        .replace(
          '<button class="primary" id="run7"',
          '<button id="apply8">Apply to 3D</button><button class="primary" id="run7"',
        ) +
      '<section id="lab" hidden>',
  )
  .replace(
    '<small>MOUSE LN　/　NAÏVE</small>',
    '<div class="head8"><span id="live8"></span><button id="out8"><i data-icon="save"></i> Export</button></div>',
  )
  .replace('Recalculate', 'Run v6')
  .replace(
    '<div class="timebox">',
    '<aside id="diag7" hidden class="readme"></aside><div class="timebox">',
  )
  .replace(
    '<option value="600">10 h',
    '<option value="60">1 h</option><option value="240">4 h</option><option value="600">10 h',
  )
  .replace(
    'Naïve B and T cells start mixed, with no antigen or preset follicle count or location.',
    'The 2D section shares this time point. Select data in Data integration.',
  )
  .replace('/*CSS*/', () => css)
  .replace('/*WORKER*/', () => worker)
  .replace('/*LARGE*/', () => (v10 ? '' : read('atlas/large.b64')))
  .replace('/*DEMO*/', () => (v10 ? '' : read('atlas/replay.b64')))
  .replace(
    '<script id="work"',
    () =>
      '<script id="record8" type="text/plain">' +
      (v10 ? '' : read('organ/record.b64')) +
      '</script><script id="work8" type="text/plain">' +
      phys +
      '</script><script id="sourcedata" type="text/plain">' +
      library +
      '</script><script id="work"',
  )
  .replace('/*JS*/', () => js)
if (v10) {
  const results = fs.existsSync('v11/results/summary.json') ? 'v11/results' : 'v10/results'
  const blob = (id, path) =>
    '<script type="application/json" id="' +
    id +
    '">' +
    (fs.existsSync(path)
      ? JSON.stringify(JSON.parse(read(path))).replaceAll('<', '\\u003c')
      : 'null') +
    '</script>'
  const terms = read('LICENSE').replaceAll('&', '&amp;').replaceAll('<', '&lt;')
  html = html
    .replace('lang="ko"', 'lang="en"')
    .replace('<title>', () => '<meta name="author" content="Hyeonjun Jeon (KAIST)"><title>')
    .replace(
      'Lymphverve <span>08</span>',
      () =>
        '<span class="brand10"><b>Lymphverve <em>13</em></b><button id="credit10" title="' +
        credit +
        '">Hyeonjun Jeon (KAIST)</button></span>',
    )
    .replace(
      '</header>',
      () =>
        '</header><dialog id="about10"><form method="dialog"><button>Close</button></form><h2>About Lymphverve</h2><p>' +
        credit +
        '</p><p>Copy this credit when sharing results, including separately distributed figures.</p><a href="' +
        repository +
        '" target="_blank" rel="noreferrer">Source and citation ↗</a><pre>' +
        terms +
        '</pre></dialog>',
    )
    .replace('Lymphverve · Mouse LN', 'Lymphverve · Recirculation')
    .replace(
      '<button data-tab="slice">',
      '<button data-tab="turn12">Recirculation</button><button data-tab="home11">Homeostasis</button><button data-tab="net10">Signaling</button><button data-tab="slice">',
    )
    .replace(/<button data-tab="evidence8">[\s\S]*?<\/nav>/, '</nav>')
    .replace(/<section id="lab" hidden>[\s\S]*?<\/main>/, '</main>')
    .replace(/<button id="audit8"[\s\S]*?<\/button>/, '<button id="audit8" hidden></button>')
    .replace(/<details class="readme">\s*<summary>Default integration[\s\S]*?<\/details>/, '')
    .replace(
      'Existing 3D history is retained until restart. Matched runs compare the reference and integrated data',
      'Applying a reference restarts the 3D model. Gene averages and stromal expression are used',
    )
    .replace('id="run7"', 'hidden id="run7"')
    .replace(
      '<section id="organ">',
      () =>
        read('v12/pane.html')
          .replace('<!--EXTRA13-->', read('v13/inputs.html'))
          .replace('<!--STATS13-->', read('v13/pane.html')) +
        read('v11/pane.html') +
        read('v10/pane.html') +
        '<section id="organ">',
    )
    .replace(
      '<div id="layers8"></div>',
      '<div id="layers8"></div><select id="field10" aria-label="Select 3D field"></select>',
    )
    .replace(
      '<button data-paint="cx">CXCL13</button>',
      '<button data-paint="signal">Fields</button>',
    )
    .replace(
      '<div id="signals8"></div>',
      '<div id="signals8"></div><p id="overview10"></p><button class="link8" id="open10">Receptors and RNA <i data-icon="arrow"></i></button>',
    )
    .replace(
      '<script id="record8"',
      () =>
        '<script id="worker12" type="text/plain">' +
        circulation +
        '</script>' +
        blob('study13', 'v13/results/study.json') +
        blob('study12', 'v12/results/study.json') +
        blob('md10', 'v10/results/molecular.json') +
        blob('balance11', 'v11/results/balance.json') +
        blob('legacyHex11', 'v10/results/hex.json') +
        blob('checks11', 'v11/results/interventions.json') +
        blob('long11', 'v11/results/continuation.json') +
        blob('hex10', results + '/hex.json') +
        blob('pathways10', '.cache/v10/kinase-pathways.json') +
        blob('candidates10', process.env.LV_CANDIDATES || '.cache/v10/resources/candidates.json') +
        blob('model10', process.env.LV_RNA || 'v10/rna.json') +
        blob('seeds10', results + '/summary.json') +
        '<script id="record8"',
    )
    .replace('Placement and conservation', 'v8 placement and conservation')
}
if (study) {
  const aux = fs
    .readdirSync('study/assets')
    .filter((f) => f.endsWith('.bin.gz'))
    .sort()
  const data = (id, f) =>
    '<script type="text/plain" id="' +
    id +
    '">' +
    fs.readFileSync('study/assets/' + f).toString('base64') +
    '</script>'
  const layers = aux
    .map(
      (f) =>
        data('layer9-' + f.slice(0, -7), f) +
        data('net9-' + f.slice(0, -7), f.slice(0, -7) + '.net.gz'),
    )
    .join('')
  html = html
    .replace('<span>08</span>', '<span>09</span>')
    .replace('Lymphverve · Mouse LN', 'Lymphverve · Boundaries and seeds')
    .replace(
      '<button data-tab="slice">',
      '<button data-tab="factors">Seed experiments</button><button data-tab="slice">',
    )
    .replace('<section id="organ">', () => read('study/pane.html') + '<section id="organ">')
    .replace(
      '<script id="record8"',
      () => data('series9', 'study.json.gz') + layers + '<script id="record8"',
    )
    .replace('id="new8">New run', 'id="new8" title="Restart with the seed below">Standard run')
}
fs.writeFileSync(
  v10 ? 'Lymphverve-Network.html' : study ? 'Lymphverve-Seeds.html' : 'Lymphverve-Organ.html',
  html +
    '\n<!--' +
    (
      read('NOTICE.txt') +
      read('organ/KINOME-LICENSE.md') +
      read('licenses/Rodda-MIT.txt') +
      read('licenses/SpatialDDLSdata-GPL-3.txt') +
      read('THIRD_PARTY.md')
    ).replaceAll('--', '–') +
    '-->',
)
