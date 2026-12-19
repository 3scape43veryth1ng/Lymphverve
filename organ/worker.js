import { Organ } from './engine.js'
import { freeze } from './frame.js'
import { sample } from './observer.js'
import { matched } from '../study/matched.js'
export function install(hooks = {}) {
  let assay, tissue
  function advance() {
    if (model.time >= 72000) return
    model.step()
    if (model.time % 600 === 0) {
      assay = sample(model, assay)
      if (model.cfg.assayBoth) tissue = sample(model, tissue, true)
    }
  }
  let model,
    playing = false,
    rate = 8,
    timer
  const send = () =>
    postMessage({
      frame: {
        ...freeze(model),
        ...hooks.extras?.(model),
        assay: assay?.measures,
        tissue: tissue?.measures,
      },
      playing,
    })
  const halt = () => {
    playing = false
    clearTimeout(timer)
  }
  function run() {
    if (!playing) return
    try {
      const begin = performance.now(),
        t = model.time
      do {
        advance()
      } while (
        model.time < 72000 &&
        model.time - t < Math.max(model.dt, rate / 9) &&
        performance.now() - begin < 100
      )
      if (model.time >= 72000) halt()
      send()
      if (playing)
        timer = setTimeout(
          run,
          Math.max(1, (1000 * (model.time - t)) / rate - (performance.now() - begin)),
        )
    } catch (e) {
      halt()
      postMessage({ error: e.message })
    }
  }
  self.onmessage = ({ data: d }) => {
    try {
      if (d.op === 'new') {
        halt()
        model = hooks.create
          ? hooks.create(d)
          : new Organ(
              d.cfg,
              d.parameters,
              d.ref,
              d.cfg.bankF ? matched(d.cfg.bankF, d.cfg.bankP) : undefined,
            )
        assay = sample(model)
        tissue = d.cfg.assayBoth ? sample(model, null, true) : null
        rate = d.rate || 8
        send()
      }
      if (!model) return
      if (d.op === 'inspect' && hooks.select) {
        postMessage({ trace: hooks.select(model, d) })
        return
      }
      if (d.op === 'set') {
        model.set(d.k, d.v)
        send()
      }
      if (d.op === 'speed') {
        rate = d.rate
        if (playing) {
          clearTimeout(timer)
          run()
        }
      }
      if (d.op === 'play') {
        halt()
        playing = true
        run()
      }
      if (d.op === 'pause') {
        halt()
        send()
      }
      if (d.op === 'step') {
        halt()
        for (let i = 0; i < d.n; i++) advance()
        send()
      }
      if (d.op === 'history') postMessage({ history: model.history, events: model.events })
    } catch (e) {
      halt()
      postMessage({ error: e.message })
    }
  }
}
if (typeof __NETWORK_BUILD__ === 'undefined' || !__NETWORK_BUILD__) install()
