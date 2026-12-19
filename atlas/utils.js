import { credit } from '../v10/credit.js'
import {
  createIcons,
  Download,
  Upload,
  FilePlus2,
  ArrowUpRight,
  RotateCcw,
  Pause,
  Play,
  ChevronLeft,
  ChevronRight,
  X,
  Check,
  FileDown,
  Layers3,
  Grid2X2,
  Hexagon,
  FolderOpen,
  SlidersHorizontal,
  ZoomIn,
  ZoomOut,
  Maximize2,
} from 'lucide'
export const $ = (id) => document.getElementById(id),
  $$ = (sel) => Array.from(document.querySelectorAll(sel))
const map = {
  import: 'FilePlus2',
  upload: 'Upload',
  save: 'Download',
  play: 'Play',
  pause: 'Pause',
  arrow: 'ArrowUpRight',
  reset: 'RotateCcw',
  back: 'ChevronLeft',
  forward: 'ChevronRight',
  close: 'X',
  check: 'Check',
  file: 'FileDown',
  layers: 'Layers3',
  grid: 'Grid2X2',
  hex: 'Hexagon',
  folder: 'FolderOpen',
  sliders: 'SlidersHorizontal',
  plus: 'ZoomIn',
  minus: 'ZoomOut',
  fit: 'Maximize2',
}
export function icons() {
  for (const el of $$('i[data-icon]')) el.setAttribute('data-lucide', map[el.dataset.icon])
  createIcons({
    icons: {
      Download,
      Upload,
      FilePlus2,
      ArrowUpRight,
      RotateCcw,
      Pause,
      Play,
      ChevronLeft,
      ChevronRight,
      X,
      Check,
      FileDown,
      Layers3,
      Grid2X2,
      Hexagon,
      FolderOpen,
      SlidersHorizontal,
      ZoomIn,
      ZoomOut,
      Maximize2,
    },
    attrs: { width: 16, height: 16, 'stroke-width': 1.8 },
  })
}
export const esc = (s) =>
  String(s ?? '').replace(
    /[&<>"']/g,
    (ch) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[ch],
  )
export const format = (x) =>
  Number.isFinite(x) ? x.toLocaleString('en-US', { maximumFractionDigits: 2 }) : '—'
export const pct = (x) => (Number.isFinite(x) ? (x * 100).toFixed(1) + '%' : '—')
export const unitName = (k) => ({ px: 'px', um: 'µm', native: 'Native units' })[k]
export const title = (d) => [d.name, d.sample].filter(Boolean).join(' · ')
export function options(el, obj, sel) {
  el.replaceChildren(...Object.entries(obj).map(([key, text]) => new Option(text, key)))
  if (sel != null && Object.hasOwn(obj, sel)) el.value = sel
}
let hide
export function toast(text, error = false) {
  clearTimeout(hide)
  const e = $('toast7')
  e.textContent = text
  e.className = error ? 'problem' : ''
  e.hidden = false
  hide = setTimeout(() => (e.hidden = true), 4600)
}
export function save(name, content, type = 'text/csv;charset=utf-8') {
  const el = document.createElement('a')
  el.href = URL.createObjectURL(new Blob([content], { type }))
  el.download = name
  el.click()
  setTimeout(() => URL.revokeObjectURL(el.href), 4000)
}
export function jsonOut(name, obj) {
  const text = JSON.stringify(
    document.getElementById('credit10') && !Array.isArray(obj) ? { ...obj, credit } : obj,
  )
  if (name === 'Lymphverve-session.json' && new Blob([text]).size > 384 * 1024 * 1024)
    return toast(
      'Session exceeds 384 MiB. Save input JSON and keep original files separately.',
      true,
    )
  save(name, text, 'application/json')
}
export function table(head, rows) {
  return (
    '<table><thead><tr>' +
    head.map((h) => '<th>' + esc(h) + '</th>').join('') +
    '</tr></thead><tbody>' +
    rows.map((r) => '<tr>' + r.map((v) => '<td>' + esc(v) + '</td>').join('') + '</tr>').join('') +
    '</tbody></table>'
  )
}
export const clock = (m) =>
  String(Math.floor(m / 60)).padStart(2, '0') + ':' + String(m % 60).padStart(2, '0')
export const go = (tab) => document.querySelector('button[data-tab="' + tab + '"]').click()
export function regionFocus() {
  window.scrollTo({ top: 0, behavior: 'smooth' })
}
