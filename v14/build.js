import fs from 'node:fs'
import { build } from 'esbuild'
import * as icons from 'lucide'
const read = (f) => fs.readFileSync(f, 'utf8')
const font = (family, file, weight) =>
  '@font-face{font-family:"' +
  family +
  '";font-weight:' +
  weight +
  ';src:url(data:font/woff2;base64,' +
  fs.readFileSync('node_modules/' + file + '.woff2').toString('base64') +
  ') format("woff2")}'
const styles =
  font('Inter', '@fontsource-variable/inter/files/inter-latin-wght-normal', '100 900') +
  font('IBM Plex Mono', '@fontsource/ibm-plex-mono/files/ibm-plex-mono-latin-500-normal', '500') +
  read('v14/style.css')
const iconsIn = (t) =>
  t.replace(
    /\{\{(\w+)\}\}/g,
    (_, name) =>
      '<svg aria-hidden="true" viewBox="0 0 24 24" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" fill="none">' +
      icons[name]
        .map(
          ([tag, a]) =>
            '<' +
            tag +
            ' ' +
            Object.entries(a)
              .map(([k, v]) => k + '="' + v + '"')
              .join(' ') +
            '/>',
        )
        .join('') +
      '</svg>',
  )
const notices = [
  'LICENSE',
  'THIRD_PARTY.md',
  'NOTICE.txt',
  'licenses/SpatialDDLSdata-GPL-3.txt',
  ...fs
    .readdirSync('licenses/human')
    .sort()
    .map((s) => 'licenses/human/' + s),
]
  .map((f) => f + '\n' + read(f))
  .join('\n\n')
const research = process.argv.includes('--research')
const output = research ? 'Lymphverve-Human-RNA.html' : 'Lymphverve-Human.html'
const js = (
  await build({
    stdin: {
      contents:
        'const research=' +
        (research ? read('private/v15/payload.json') : 'null') +
        ';\n' +
        iconsIn(read('v14/app.js')) +
        '\ndocument.getElementById("notices").textContent=' +
        JSON.stringify(notices),
      resolveDir: process.cwd() + '/v14',
    },
    loader: { '.csv': 'text' },
    target: 'es2022',
    bundle: true,
    minify: true,
    legalComments: 'none',
    write: false,
  })
).outputFiles[0].text.replace(/<\/script/gi, '<\\/script')
fs.writeFileSync(
  output,
  iconsIn(read('v14/shell.html'))
    .replace('/*styles*/', () => styles)
    .replace('/*app*/', () => js),
)
console.log('Built ' + output)
