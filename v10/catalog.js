// Concentrations, affinities and molecule counts below are in model units.
// Papers constrain directions, not these numerical rate constants.
const ln = 'mouse LN'
export const evidence = {
  rodda: [ln, '10.1016/j.immuni.2018.04.006', 'stromal RNA · GSE112903'],
  ifng: [ln, '10.1016/j.immuni.2010.12.016', 'Fig. 5–7 · T → LEC, JAK1/STAT1, Prox1'],
  balance: ['multiple tissues', '10.4110/in.2014.14.4.182', 'Table I, Fig. 1, p.184 · review'],
  speculation: [ln, '10.1016/j.immuni.2011.01.005', 'Fig. 1 · commentary, proposed B → FRC → VEGF'],
  th2: ['airway / culture', '10.1038/ncomms7196', 'Fig. 1–4,6–9 · IL4/13, JAK1'],
  th17: ['airway / culture', '10.1038/mi.2017.76', 'Fig. 1–3,5–7 · TRAF6, resolution'],
  cornea: ['cornea', '10.1038/mi.2017.76', 'discussion pp.8–9 · indirect VEGF'],
  fd: [ln, '10.1084/jem.20132409', 'MRC lineage · Jarjour et al.'],
  mechanics: [ln, '10.1038/s41590-022-01272-5', 'stromal tension'],
  model: [ln, null, 'hypothesis · effective pathway, no measured rate'],
  prior: [ln, null, 'physiology prior · numerical rates uncalibrated'],
}
const signals = []
const chem = (id, D, from, options = {}) =>
  signals.push({ id, mode: 'soluble', D, from, decay: 0.0048, ...options })
// First four retain the prior model's stromal release functions and ECM exchange.
chem('CXCL13', 13, {}, { gene: 'Cxcl13' })
chem('CCL19', 20, {}, { gene: 'Ccl19' })
chem('CCL21', 17, {}, { gene: 'Ccl21a' })
chem('IL7', 23, {}, { gene: 'Il7' })
chem('CXCL12', 16, { FRC: 0.019, Pericyte: 0.012 })
chem('S1P', 9, { LEC: 0.004 }, { plasma: 0.14, exchange: 0.035, decay: 0.022 })
chem('7a25OHC', 8, { FRC: 0.007 }, { gene: 'Ch25h', decay: 0.02 })
chem('BAFF', 18, { FRC: 0.009, Mac: 0.004 }, { gene: 'Tnfsf13b' })
chem('TNF', 17, { B: 0.0012, Mac: 0.002 }, { gene: 'Tnf' })
chem('VEGFA', 12, { FRC: 0.012, B: 0.0008, Mac: 0.005 }, { matrix: [0.001, 0.002, 1] })
chem('VEGFC', 11, { FRC: 0.008, Mac: 0.01 })
chem('IFNG', 18, { T: 0.012 }, { by: 'IFNG', gene: 'Ifng' })
chem('IL4', 20, { T: 0.028 }, { by: 'IL4' })
chem('IL13', 18, { T: 0.026 }, { by: 'IL13' })
chem('IL17A', 18, { T: 0.028 }, { by: 'IL17A' })
chem('TGFB1', 12, { Mac: 0.006, FRC: 0.002 })
chem('FGF2', 12, { FRC: 0.004 })
chem('HGF', 9, { Pericyte: 0.008 })
chem('CX3CL1', 14, { LEC: 0.003 })
chem('CCL20', 19, { Mac: 0.015 }, { by: 'NFkB' })
chem('APRIL', 18, { Mac: 0.002 }, { gene: 'Tnfsf13' })
chem('ANGPT1', 10, { Pericyte: 0.008 })
chem('ATP', 35, { T: 0.001, B: 0.001, FRC: 0.004 }, { by: 'stress', decay: 0.06 })
chem('Adenosine', 35, {}, { precursor: 'ATP', conversion: 0.025, decay: 0.04 })
chem('IL2', 19, { T: 0.023 }, { by: 'IL2' })
chem('Antigen', 6, {}, { inlet: 1, decay: 0.0008 })
for (const [id, from, by] of [
  ['LT', { B: 1 }, 'LT'],
  ['RANKL', { FRC: 1 }, 'mrc'],
  ['ICAM1', { FRC: 0.6, DC: 0.3, LEC: 1, BEC: 1 }],
  ['VCAM1', { FRC: 0.6, BEC: 0.9 }],
  ['CD40L', { T: 1 }, 'CD40L'],
  ['pMHC', { DC: 1, B: 1, LEC: 0.2 }, 'pMHC'],
  ['CD80', { DC: 1, B: 0.7 }, 'CD80'],
  ['PDL1', { LEC: 1, DC: 0.1 }],
  ['DLL4', { BEC: 1 }],
])
  signals.push({ id, mode: 'contact', from, by })
signals.push({ id: 'Tension', mode: 'force', from: {} })
const rules = []
// Rule gains are effective signs/weights. Multiple outputs are parallel proxies.
const add = (ligand, receptor, to, kd, effects, source = 'prior', extra = {}) => {
  const id = [ligand, receptor, to].join('/')
  rules.push({
    id,
    ligand,
    receptor: receptor.split('+'),
    to: to.split(' '),
    kd,
    effects,
    source,
    ...extra,
  })
}
const test = { explore: true }
add('CXCL13', 'Cxcr5', 'B T DC Mac', 0.7, { R5: 1, ERK: 0.25 }, 'rodda', {
  taxis: 1,
  expression: { T: 0.09, B: 1, DC: 0.02, Mac: 0.04 },
  uptake: 0.00058,
})
for (const l of ['CCL19', 'CCL21'])
  add(l, 'Ccr7', 'T B DC Mac', 1.1, { R7: 1 }, 'rodda', {
    taxis: 1,
    expression: { T: 1, B: 0.23, DC: 0.83, Mac: 0.1 },
    uptake: 0.00045,
  })
add('IL7', 'Il7r+Il2rg', 'T', 0.33, { Survival: 0.6, STAT5: 0.6 }, 'rodda', { uptake: 0.00072 })
add('CXCL12', 'Cxcr4', 'B T DC', 0.19, { AKT: 0.22 }, 'balance', { taxis: 0.055 })
add('S1P', 'S1pr1', 'T B', 0.12, { Egress: 1 }, 'prior', { taxis: 0.008 })
add('7a25OHC', 'Gpr183', 'B DC', 0.08, { AKT: 0.18 }, 'prior', { taxis: 0.035 })
add('BAFF', 'Tnfrsf13c', 'B', 0.08, { NFkB: 0.35, Survival: 0.5 }, 'rodda')
add('LT', 'Ltbr', 'FRC', 1.5, { StromalLT: 1, NFkB: 0.4 }, 'fd')
add('TNF', 'Tnfrsf1a', 'FRC LEC', 0.18, { StromalTNF: 1, NFkB: 0.3 }, 'rodda')
add('RANKL', 'Tnfrsf11a', 'Mac', 0.7, { NFkB: 0.45 }, 'rodda')
add('VEGFA', 'Kdr', 'LEC BEC', 0.09, { Growth: 0.43, ERK: 0.4, AKT: 0.25 }, 'balance')
add('VEGFC', 'Flt4', 'LEC', 0.065, { Growth: 0.62, ERK: 0.4, AKT: 0.45 }, 'balance')
add('IFNG', 'Ifngr1+Ifngr2', 'LEC', 0.08, { JAK1: 0.75, STAT1: 1, Identity: -0.64 }, 'ifng', {
  via: ['JAK1', 'STAT1'],
})
add('Tension', 'Itgb1', 'FRC', 0.12, { FAK: 0.55, YAP: 0.48 }, 'mechanics')
add('ICAM1', 'Itgal+Itgb2', 'B T DC', 1.1, { Adhesion: 0.62, FAK: 0.21 }, 'balance')
add('VCAM1', 'Itga4+Itgb1', 'B T', 0.95, { Adhesion: 0.37 }, 'balance')
add('LT', 'Ltbr', 'FRC', 1.5, { Vegfa: 0.8 }, 'speculation', { ...test, id: 'LT/FRC/VEGF' })
for (const l of ['IL4', 'IL13'])
  add(l, 'Il4ra+Il13ra1', 'LEC', 0.08, { JAK1: 0.6, STAT6: 0.8, Identity: -0.48 }, 'th2', {
    ...test,
    via: ['JAK1'],
  })
add('IL17A', 'Il17ra+Il17rc', 'LEC', 0.09, { TRAF6: 1, Identity: -0.6 }, 'th17', {
  ...test,
  via: ['TRAF6'],
})
add('IL17A', 'Il17ra+Il17rc', 'Epithelium', 0.09, { Vegfc: 0.6, Vegfd: 0.7 }, 'cornea', test)
add('TGFB1', 'Tgfbr1+Tgfbr2', 'LEC', 0.08, { SMAD: 0.8, Identity: -0.31 }, 'balance', test)
add('HGF', 'Met', 'LEC', 0.08, { Growth: 0.38 }, 'balance', test)
add('FGF2', 'Fgfr1', 'LEC', 0.12, { Growth: 0.35, ERK: 0.38 }, 'balance', test)
add('CX3CL1', 'Cx3cr1', 'DC', 0.12, { Adhesion: 0.3 }, 'balance', { ...test, taxis: 0.08 })
add('CCL20', 'Ccr6', 'DC B', 0.1, { AKT: 0.2 }, 'model', { ...test, taxis: 0.1 })
add('ANGPT1', 'Tek', 'BEC', 0.1, { Barrier: 0.6 }, 'model', test)
add('DLL4', 'Notch1', 'T', 1, { Notch: 0.4 }, 'model', test)
add('APRIL', 'Tnfrsf13b', 'B', 0.1, { Survival: 0.24 }, 'model', test)
add('ATP', 'P2rx7', 'Mac DC', 0.01, { Calcium: 0.65 }, 'model', test)
add('Adenosine', 'Adora2a', 'T', 0.012, { ERK: -0.32 }, 'model', test)
add('Tension', 'Piezo1', 'T B FRC', 0.18, { Calcium: 0.35 }, 'model', test)
add('IL2', 'Il2ra+Il2rb+Il2rg', 'T', 0.05, { STAT5: 0.8, Survival: 0.25 }, 'model', test)
add('Antigen', 'BCR', 'B', 0.006, { BCR: 1, Syk: 0.85 }, 'model', { ...test, stimulus: true })
add('Antigen', 'Endocytosis', 'DC LEC', 0.005, { Presentation: 1 }, 'model', {
  ...test,
  stimulus: true,
})
add('pMHC', 'TCR', 'T', 0.35, { TCR: 1, Lck: 0.7 }, 'model', test)
add('CD80', 'Cd28', 'T', 0.4, { Costim: 1 }, 'model', test)
add('PDL1', 'Pdcd1', 'T', 0.35, { Checkpoint: 1 }, 'balance', test)
add('CD40L', 'Cd40', 'B DC', 0.22, { Help: 1, NFkB: 0.42 }, 'model', test)
export const catalog = { signals, rules }
