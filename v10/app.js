import { circulationUI } from '../v12/ui.js'
import { dashboard } from './ui.js'
globalThis.lymphDashboard = dashboard
import('../organ/ui.js')
document.getElementById('credit10').onclick = () => document.getElementById('about10').showModal()

circulationUI()
