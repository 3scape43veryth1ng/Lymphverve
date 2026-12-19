import fs from 'node:fs'
import { build } from 'esbuild'
import { gzipSync } from 'node:zlib'
const read = (f) => fs.readFileSync(f, 'utf8')
const bundle = async (entry) =>
  (
    await build({
      entryPoints: ['atlas/' + entry + '.js'],
      target: 'es2022',
      write: false,
      bundle: true,
      minify: true,
      legalComments: 'none',
      loader: { '.csv': 'text' },
    })
  ).outputFiles[0].text.replace(/<\/script/gi, '<\\/script')
const fonts = [
  '@fontsource-variable/inter/files/inter-latin-wght-normal.woff2',
  '@fontsource/ibm-plex-mono/files/ibm-plex-mono-latin-500-normal.woff2',
]
const css = (read('boundary/ui.css') + read('atlas/style.css')).replace(/FONT([01])/g, (_, n) =>
  fs.readFileSync('node_modules/' + fonts[n]).toString('base64'),
)
const [js, worker] = await Promise.all([bundle('ui'), bundle('worker')])
const library = gzipSync(
  JSON.stringify(
    Object.fromEntries(
      ['sc_mouse', 'rodda', 'visium_pbs', 'xenium_A'].map((f) => [
        f,
        read('atlas/examples/' + f + '.csv'),
      ]),
    ),
  ),
).toString('base64')
const html = read('boundary/shell.html')
  .replace('Lymphverve · 소포 경계 연구', 'Lymphverve · Atlas & Hexbin')
  .replace('<span>06</span>', '<span>07</span>')
  .replace(
    /<nav>[\s\S]*?<\/nav>/,
    '<nav><button data-tab="slice" class="sel">2D 절편</button><button data-tab="lab">3D 비교</button><button data-tab="sources">데이터 통합</button><button data-tab="vis">공간 RNA</button><button data-tab="study">v6 검증</button></nav>',
  )
  .replace('<section id="lab">', () => read('atlas/shell.html') + '<section id="lab" hidden>')
  .replace('새로 계산', 'v6 새 계산')
  .replace(
    '<div class="timebox">',
    '<aside id="diag7" hidden class="readme"></aside><div class="timebox">',
  )
  .replace(
    '<option value="600">10시간',
    '<option value="60">1시간</option><option value="240">4시간</option><option value="600">10시간',
  )
  .replace(
    '항원 자극 없이 섞인 미경험 B·T세포에서 출발합니다. 소포의 위치와 개수는 지정하지 않습니다.',
    '시각을 2D 절편과 공유합니다. 자료를 적용한 계산은 데이터 통합에서 시작합니다.',
  )
  .replace('/*CSS*/', () => css)
  .replace('/*WORKER*/', () => worker)
  .replace('/*LARGE*/', () => read('atlas/large.b64'))
  .replace('/*DEMO*/', () => read('atlas/replay.b64'))
  .replace(
    '<script id="work"',
    () => '<script id="sourcedata" type="text/plain">' + library + '</script><script id="work"',
  )
  .replace('/*JS*/', () => js)
fs.writeFileSync(
  'Lymphverve-Atlas.html',
  html + '\n<!--' + read('NOTICE.txt').replaceAll('--', '–') + '-->',
)
