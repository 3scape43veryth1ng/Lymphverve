import { build } from 'esbuild'
import fs from 'node:fs'
const read = (f) => fs.readFileSync(f, 'utf8'),
  b64 = (f) => fs.readFileSync(f).toString('base64')
const fonts = [
  '@fontsource-variable/inter/files/inter-latin-wght-normal.woff2',
  '@fontsource/ibm-plex-mono/files/ibm-plex-mono-latin-500-normal.woff2',
]
let css = (
  read('src/ui.css') +
  read('mouse/ui.css') +
  read('follicle/ui.css') +
  read('interaction/ui.css')
).replace(/FONT([01])/g, (_, n) => b64('node_modules/' + fonts[n]))
const js = (
  await build({
    entryPoints: ['interaction/ui.js'],
    bundle: true,
    minify: true,
    write: false,
    loader: { '.png': 'dataurl', '.csv': 'text' },
    legalComments: 'none',
    target: 'es2022',
  })
).outputFiles[0].text
const html = read('interaction/shell.html')
  .replace('/*CSS*/', () => css)
  .replace('/*JS*/', () => js)
  .replace('NOTICES', () => read('NOTICE.txt').replaceAll('--', '–'))
fs.writeFileSync('Lymphverve-Interactions.html', html)
