import { run } from './engine.js'
import { run as multiscale } from '../v13/engine.js'
onmessage = ({ data }) => {
  try {
    const { hybrid, params, reference, ...cfg } = data
    const result = (hybrid ? multiscale : run)(
      { ...cfg, ...params },
      (row, frame, result) => {
        if (frame)
          postMessage({
            type: 'frame',
            cfg: result.cfg,
            markers: result.markers,
            geometry: row.minute === 0 ? result.geometry : null,
            frame,
            rows: result.rows.slice(
              row.minute === 0 ? 0 : Math.max(1, 1 + Math.floor((row.minute - 1) / 360) * 36),
            ),
          })
        else postMessage({ type: 'progress', hour: row.minute / 60 })
      },
      360,
      reference,
    )
    postMessage({ type: 'done', rows: result.rows, tracking: result.tracking })
  } catch (e) {
    postMessage({ type: 'error', message: e.message })
  }
}
