import { live } from './live.js'
self.onmessage = ({ data: { arm, seed, end, parameters } }) => {
  try {
    live(arm, seed, end, (x) => postMessage(x), parameters)
  } catch (e) {
    postMessage({ error: e.message })
  }
}
