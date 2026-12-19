# Resting mouse lymphocyte recirculation and challenge

Lymphverve was created by Hyeonjun Jeon (KAIST).

This page describes **Single pool · v12**. For the current default, see [Multiscale · v13](MULTISCALE.md).

Use **Recirculation** to test whether a tissue arrangement survives after removing its initial spatial template. Choose **Mixed** for a separate self-organization experiment. A run lasts 1–336 hours. Select an FRC bank, motion and traffic seeds, and a resting or soluble challenge experiment. Set source and signaling parameters in **Supply and signaling**. Run the simulation locally, inspect individual T and B cells, scrub through saved frames, or export a time series and trajectory. An offline build with recorded experiments allows replay without running the solver.

The **3D model** and **Signaling** tabs run a separate two-second model. They open with **Anatomy at time zero**. Choose **Mixed · emergence** to restore the old start. Matched runs with anatomical initialization use the same four-bank preparation as the long solver. The short solver retains the v11 open boundary and the full reaction network. The **Homeostasis** tab still reports that solver and its historical recordings. The time series and controls of these two solvers are independent.

## Interpretation and scope

* This is a synthetic 252 µm mouse lymph node with a reduced systemic reservoir. Cell numbers are counts in that volume. No output is an estimate of the total cellularity of an intact mouse node.
* Separation at time zero tests maintenance. A mixed start tests formation. Two surviving candidates do not establish persistence of every original follicle. The readout cannot identify a germinal center.
* The long solver treats short-range encounters as stochastic exchanges in a moving material frame. It shares the capsule, vascular geometry, flow calculation, reference packing law and follicle reader with the two-second solver. It does not integrate the detailed contact dynamics, receptor registry, gene-expression predictor or molecular trajectories at this time scale. Agreement in initial coordinates is a software check. Equivalence of the subsequent trajectories has not been established.
* The experiment tests an adult tissue. Delayed recruitment represents successful production, maturation and selection at population level. There is no embryonic organogenesis, whole thymus or marrow simulation, trained lineage classifier or explicit TCR/BCR sequence.
* All numerical constants below are exploratory. Two preliminary 48-hour runs on FRC 301 and 302 with motion 301 and traffic 302 suggested overly long B turnover. Effective sinus contact length changed from 5.4 to 6.6 µm, and T and B passage rates changed from 2.35 and 1.65 to 2.45 and 2.55 per hour of effective exposure. Follow-up pilots checked the source model and pulse. The final initialization increased the preference for peripheral sites at time zero. The final vessel law also includes basal turnover. Pilot trajectories are excluded from the primary screen. The comparison does not qualify as independent calibration on animals.

## Material and cells

The placement bank reserves lattice sites occupied by any of four generated stromal graphs before assigning the same initial lymphocytes, DCs and macrophages to each graph. The long model uses the remaining material sites and an exclusion rule of one lymphocyte per site. A crowded HEV can fail to admit a cell. A division without a nearby free site fails and is counted. This spatial discretization limits possible expansion. The model has no count or ratio controller, replacement quota, or hard limit on volume strain.

The anatomical option ranks lymphocyte coordinates by distance to three temporary reference centers and by normalized radius. B and T cells exchange starting coordinates while keeping their identities. Neighbor composition initializes continuous stromal states. Only the resulting cells and state variables survive initialization. The long solver discards template and bank parameters before stepping. The map never contributes a target, potential, chemokine field, or exit rule. The mixed option starts with the existing HEV-based seeding and no mature FDC-like nodes. The fold and angular coverage of the simulated node are geometric assumptions.

Time advances in one-minute intervals. Cells exchange neighboring sites or step into vacancies. T and B move with different attempt probabilities. The probability of accepting a proposed exchange depends on the joint change in CCR7-like and CXCR5-like signal for the participating cells. Local signals depend on changing FRC states. Every five minutes the model recomputes a weighted B versus T contact proxy for LT/TNF support. FDC and T-zone stromal states can rise or fall. The effective signal kernel has a 16 µm width and a 41 µm cutoff with a nearest-FRC fallback. Local advection skews this kernel. These fields approximate local transport and have arbitrary units.

The pressure solver in [organ/fluid.js](organ/fluid.js) updates hourly from occupancy, stromal traction, scaled spacing, lymphatic permeability and vascular exchange. Effluent flow affects capture. Each minute the log-volume law uses cell packing, network traction and recoil. Edges adjust their rest lengths as the capsule deforms. Motion is relative to an isotropically deforming reticular scaffold. The long solver omits nonaffine fiber displacements. Its mixing rates and field length scales require measurements.

## Circulation, survival and accounting

The model has separate T and B blood pools, an HEV waiting compartment, tissue, delayed efferent return and a precursor pipeline. The reservoir stands for the blood and other accessible recirculation compartments of this reduced node. It omits explicit spleen residence after maturation, migration through other nodes and circadian gating.

| Mechanism | Implementation and units |
| --- | --- |
| Development | Mean inputs of 3.25 thymic emigrants and 8 immature marrow-derived B cells per hour. The model uses mean delays of 24 and 36 h with a 0.4 B selection probability for a simplified peripheral maturation stage. Initial pipelines include pending emigrants. These delays represent reduced transport and selection and have no claim to be full developmental durations. |
| Blood to node | Initial circulating pools of 1,600 T and 1,250 B cells. Encounters follow Poisson rates proportional to the circulating lineage, effective HEV area and inflammation. CD62L/PNAd arrest uses a local stromal cue. Cells wait 1–2 min before entry attempts and return to circulation after eight unsuccessful minutes. |
| Node to blood | Proximity to real model sinus branches weights accessible surface. S1PR1 competence recovers with a 45 min time constant, CCR7-like signaling opposes passage, activation delays egress and flow limits capture. Cells keep the same ID and clone through a 45–135 min lymph return delay. The initial node population is competent to exit. |
| Lifetimes | Each five-minute update samples a random death event. Local IL-7 for T cells and BAFF for B cells are reduced by nearby demand. BAFF includes stromal and macrophage terms. Survival relaxes toward local availability over four hours. Baseline hazards are 0.00065 and 0.00085 per hour, with excess hazard under deprivation and postactivation contraction. Cells also die in blood. This is a survival hazard model without detailed replicative aging. |
| Challenge | A synthetic soluble pulse enters from the afferent side. Antigen availability and presentation have different lags. A random 3.6% of clones are responsive in this deliberately enriched test. T stimulation depends on DC proximity. B activation depends on soluble signal and local T help. Daughter cells inherit the clone. No proliferation occurs in resting runs. Homeostatic proliferation in lymphopenia is omitted. |
| Endothelium | Induced VEGF-like activity increases effective lymphatic surface. IFN-γ inhibits growth and increases regression. Optional IL-4/13 and IL-17A inhibition are cross-tissue hypotheses. Effective surface alters permeability, contact opportunities and vessel rendering. The proxy does not create explicit endothelial tips, branches or anastomoses. |
| Readout | Bcl2, Cd69, Ccr7, Cxcr5, S1pr1, Mki67, Irf4 and Ifng are normalized functional proxies, including activation, cycling and a generic differentiation tendency. The specific cell fate, somatic mutation, affinity selection and GC zones are unresolved. |

Each ten-minute sample checks the following changes for each lineage. The systemic sum includes precursor, blood, HEV waiting, lymph and tissue cells. Entry and exit are internal transfers. “New source entries” counts first admissions of newly matured cells. “Re-entries” counts repeat visits, including returns of initial tissue residents. Other first admissions include cells already present in blood or lymph at time zero.

```text
Δ tissue = admitted + divisions − captured − tissue deaths
Δ system = production − failed selection + divisions − tissue deaths − blood deaths − diverted exits
Δ HEV waiting = arrested − admitted − expired
```

The clock counts cell-minutes spent in tissue and exposure-weighted cell-minutes near the sinus. Inverse turnover is the former divided by exits. The result differs from an individual completed residence because tissue stays are censored. At the time of release, the no-return control diverts future exits from the modeled system. It has no compensating inflow. This is a deliberately extreme control on a finite reservoir.

## Reproduce the studies

Use Node 24, Python 3.10 or later and the [research dependencies](NETWORK.md). The Python launcher requires the standard library. The optional legacy displacement audit also uses NumPy and pandas. Run from the project directory. Use separate fresh folders to avoid overwriting experiments.

```sh
npm ci
npm test
node v12/experiment.js rest 301 0 private/one
python v12/sweep.py --jobs 4
node v12/summarize.js
node v12/locations.js
python v12/cohort.py
python v12/sweep.py --extra --jobs 4 --out v12/extra-runs
node v12/followup.js
node v10/experiment.js 301 301 401 60 private/fine baseline v12/short.json
node v10/experiment.js 302 301 401 60 private/fine baseline v12/short.json
npm run build
```

The optional v11 audit takes the original recording from [the 18-hour procedure](HOMEOSTASIS.md).

```sh
python v12/legacy.py private/long/emergence-baseline-301-301-301.json.gz
```

The audit pairs surviving cell IDs between adjacent hourly snapshots. It measures net displacement in the reference material frame, excluding uniform expansion or contraction. Fast excursions between samples are unobserved. The counterfactual column substitutes the first six hours' exposure fraction and holds observed cell-time and conditional capture rate fixed. It is an accounting diagnostic. It cannot identify a causal effect of relocating vessels.

### Primary protocol

The [protocol](v12/protocol.json) specifies four FRC banks and two pairs of motion and traffic streams for resting anatomical starts. The mixed and pulse experiments use the first pair. All use placement 301. Primary resting runs last 168 hours. A challenge applies a six-hour pulse at hour 24. All pre-pulse measurements must match their resting counterpart. Mechanistic controls use FRC 301 and the first stream. Some last 48 or 72 hours. Match the clock when comparing controls. No-source also omits pending precursors at initialization.

1. During the last 48 hours, every ten-minute sample must keep total count and relative volume within 5% of their starts, each lineage within 10%, and the B fraction among T and B cells within five percentage points. The final two daily mean counts must differ by no more than 1% of starting count.
2. The last 24 hours must contain an uninterrupted pair of separate FDC-associated B-rich regions. The existing [three-dimensional assay](NETWORK.md) checks size, shape, contrast, nonoverlap and one-to-one continuity at a local B fraction of 70% on the tissue mask. The 65%, 75% and whole-support checks measure sensitivity. Full-duration persistence is reported separately.
3. Both tests must pass in the same trajectory. These are operational criteria. A small late drift can accompany a different cell composition. Neither can establish physiological normality.

The extra study was added after inspecting early resting results. It repeats the first stream to 336 hours and changes HEV encounter rates for both lineages by ±20% in separate seven-day runs. The initial week of each extension must match its original trajectory exactly. These are sensitivity checks and cannot change the primary result.

### Output files

* `summary.csv`, `hourly.csv` and `checks.csv` give condition endpoints, budgets and input hashes. `frames.csv` independently replays candidate counts from saved frames. The original ten-minute observations alone determine continuity. `paired-pulse.csv` reports peak pointwise differences from matched resting runs.
* `locations.csv` reports intersection over union for sets of tissue probes reaching a local B fraction of 70%. It compares each resting frame to the initial map, the mixed-start run and the pulse run on the same graph. This is spatial overlap, independent of candidate shape or pair continuity.
* `matched-18h.csv` compares the two initializations at the same clock using stream A. `resident-cells.csv.gz` follows every ID inside the node at 24 h, immediately before the pulse. The combination of FRC bank and ID identifies a matched cell. Later frames distinguish absence, return with a higher visit number and continuous residence. Absence alone cannot identify death. Net displacement is the distance between material positions in the same visit. Daughter IDs and new arrivals do not enter this cohort.
* `resident-summary.csv` reports presence and same-visit counts among those IDs. Marker means and median displacements require the same visit in **both** arms. Missing results mean there were no qualifying pairs. The exploratory active subgroup uses a rounded pulse Cd69 score above 0.2 at each observation, which selects for response and presence. It cannot estimate a treatment effect or a fate probability. Selection among survivors increases with time.
* `followup.csv` and `daily.csv` report sensitivity and late drift. `study.json` stores a local replay subset. Browser exports contain available snapshots and the ten-minute record. Raw gzipped runs include all six-hour frames. The visual timeline samples frames without interpolating cell paths.
* Each snapshot row contains ID, type (0 T, 1 B), material site index, clone, generation, number of visits, origin, cumulative hops, then scores in the listed marker order. Site coordinates are in reference micrometers. Multiply by frame scale divided by 0.36 for physical coordinates. Raw snapshots do not resolve individual events between frames.
* Keep recordings, compiled HTML and local data out of public source releases.

## Evidence and limits

| Study | Scope |
| --- | --- |
| [Rane et al., eLife 2022](https://doi.org/10.7554/eLife.78168) and [Guichard et al., eLife](https://doi.org/10.7554/eLife.27215) | Thymic output, long survival of murine naïve T cells, and IL-7 and tonic TCR support distinguish lymphocyte lifetime from residence in one node. |
| [Khan, Journal of Immunology 2009](https://doi.org/10.4049/jimmunol.0800933), Fig. 1 | Immature marrow-derived B cells generally pass through transitional splenic stages before joining the mature pool. |
| [Link et al., Nature Immunology 2007](https://doi.org/10.1038/ni1513) and [Cremasco et al., Nature Immunology 2014](https://doi.org/10.1038/ni.2965) | T-zone FRC support and follicular FRC-derived BAFF. Follicular FRC and FDC states overlap in the reduced model, which limits lineage interpretation. |
| [Mionnet et al., Blood 2011](https://doi.org/10.1182/blood-2011-07-367409), [Grigorova et al., Nature Immunology 2009](https://doi.org/10.1038/ni.1682), [Cruz de Casas et al.](https://doi.org/10.1038/s41577-023-00965-8) | HEV pockets, cortical sinus entry, S1PR1-dependent capture and subset-dependent recirculation. Passage constants and accessible lengths remain uncertain. |
| [Sinha et al., Immunity 2009](https://pubmed.ncbi.nlm.nih.gov/?term=%22B+lymphocytes+exit+lymph+nodes%22) | B cells exit through cortical lymphatic sinuses. Sinus encounter and response to S1P are distinct. |
| [Angeli et al., Immunity 2006](https://pubmed.ncbi.nlm.nih.gov/?term=%22B+cell-driven+lymphangiogenesis%22), [Kataru et al., Immunity 2011](https://doi.org/10.1016/j.immuni.2010.12.016), [Shin and Lee 2014](https://doi.org/10.4110/in.2014.14.4.182) | B-associated vessel growth, T-cell IFN-γ restraint and post-inflammatory regression. The relative weight assigned to each source is hypothetical. |
| [Shin et al., Nature Communications 2015](https://doi.org/10.1038/ncomms7196) and [Park et al., Mucosal Immunology](https://doi.org/10.1038/mi.2017.76) | IL-4/13 and IL-17A inhibition are context dependent. Airway and cell culture findings are separated from the resting node. |
| [Assen et al.](https://doi.org/10.1038/s41590-022-01257-4), [Horsnell et al.](https://doi.org/10.1038/s41590-022-01272-5), [Stebegg et al.](https://doi.org/10.3389/fimmu.2018.02469) | Mechanical feedback and antigen-dependent selection motivate separate volume, primary follicle and activation endpoints. |
