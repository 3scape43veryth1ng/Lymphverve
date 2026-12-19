import { run } from './replay.js'
self.onmessage = ({ data: { arm, seed, end } }) => {
  try {
    run(arm, seed, end, (v) => postMessage(v))
  } catch (e) {
    postMessage({ error: e.message })
  }
}
