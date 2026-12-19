import { run } from './engine.js'
onmessage = ({ data }) => {
  try {
    const result = run(data, (row, frame, result) => {
      if (frame)
        postMessage({
          type: 'frame',
          cfg: result.cfg,
          markers: result.markers,
          geometry: row.minute === 0 ? result.geometry : null,
          frame,
          rows: result.rows.slice(row.minute === 0 ? 0 : Math.max(1, result.rows.length - 36)),
        })
      else postMessage({ type: 'progress', hour: row.minute / 60 })
    })
    postMessage({ type: 'done', rows: result.rows })
  } catch (e) {
    postMessage({ type: 'error', message: e.message })
  }
}
