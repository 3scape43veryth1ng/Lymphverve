import fs from 'node:fs'
import { build } from 'esbuild'
const read = (f) => fs.readFileSync(f, 'utf8')
const bundle = async (file) =>
  (
    await build({
      entryPoints: ['boundary/' + file + '.js'],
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
const style = read('boundary/ui.css').replace(/FONT([01])/g, (_, n) =>
  fs.readFileSync('node_modules/' + fonts[n]).toString('base64'),
)
const [js, worker] = await Promise.all([bundle('ui'), bundle('worker')])
const html = read('boundary/shell.html')
  .replace('/*CSS*/', () => style)
  .replace('/*WORKER*/', () => worker)
  .replace('/*LARGE*/', () => read('boundary/large.b64'))
  .replace('/*DEMO*/', () => read('boundary/replay.b64'))
  .replace('/*JS*/', () => js)
fs.writeFileSync(
  'Lymphverve-Boundaries.html',
  html + '\n<!--' + read('NOTICE.txt').replaceAll('--', '–') + '-->',
)
