# Open boundaries and resting mouse lymph nodes

Lymphverve was created by Hyeonjun Jeon (KAIST).

These instructions concern v11. In the current two-second viewer select **Mixed · emergence** under **Signaling** to reproduce the v11 mixed-start experiment. For the independent multi-day solver see [Recirculation](RECIRCULATION.md).

The question is whether lymphocyte traffic, three-dimensional sorting and stromal feedback can support stable populations and separate B-rich regions at the same time. The browser opens with the **open** boundary model. Select **Homeostasis** to read the current ledger and **Boundary settings** to switch models. Select **Legacy** to reproduce the previous one-pass entry and limited contraction. Use **Apply and restart** after changing a boundary model, PNAd availability or receptor sensitivity. The 3D controls for entry, exit and pressure can be changed during a live run. Export state and history before restarting.

## Reproduce the paired experiment

Install Node and the Python dependencies in [the research guide](NETWORK.md). Use an activated Python environment and run these commands from the project root. Each six-hour trajectory takes 10,800 mechanical steps. The scheduler lets you reduce CPU consumption with `--jobs 1`. Output paths below are local. Keep animal-level inputs and private results out of the public source tree.

```sh
node v10/experiment.js 301 301 301 10 private/smoke baseline v11/resting.json
python v10/sweep.py --folder v11/runs --input v11/resting.json
python v10/sweep.py --folder v10/local
python v10/analyze.py v10/local v10/results
node v10/diagnose.js v10/local v10/results
python v10/analyze.py v11/runs v11/results
node v10/diagnose.js v11/runs v11/results
node v11/audit.js v11/runs v11/results v10/local
node v11/controls.js v11/results
python v11/reference.py
python v11/summarize.py
node v10/experiment.js 301 301 301 1080 private/long baseline v11/extended.json
node v11/continuation.js private/long v11/runs v11/results
npm run build
```

The headless entry point retains the legacy equations when the configuration omits `homeostasis`. The optional last argument to the audit loads the paired v10 directory. The audit checks the graph, placement and motion hashes, observation times and mass budgets. Run the strict Python analysis too. It checks the full seed grid, common parameters, initialization, unstimulated activation and saved trajectories. Rebuilding embeds the local comparison in **Homeostasis**. The **Signaling** replay uses the open results when available and labels older archives as legacy. The raw standalone file may contain private inputs, including model weights and recorded experiments.

### What each experiment measures

* The main design crosses two FRC graphs, two initial placements and three motion streams. The boundary seed stays at 301. These are twelve paired numerical conditions sharing random streams. They share inputs and cannot be interpreted as independent animals. Version changes can alter subsequent encounters even when initial states match.
* Emergence mode uses the generated vasculature and capsule, HEV-associated placement and a nonspatial type composition prior. The baseline has no antigen, no mature FDC seed, no zone lookup table and no assigned follicle count. It starts with a populated node. This experiment does not reconstruct embryogenesis.
* `v11/protocol.json` records the six-hour screening criteria. Across all 37 observations, total count and relative volume must stay within 5% of their respective starting values. T and B counts must each stay within 10%. Absolute net change in total count from hours four to six must average at most 1% of initial count per hour. These tolerances are operational choices. The dynamics never read them.
* Pair persistence uses the existing [3D observer](NETWORK.md#run-an-experiment). Two nonoverlapping FDC-associated B-rich regions must be separately trackable for the final 120 minutes on the tissue mask, at a local B fraction of 70%. The same pair must persist across all 13 observations. Number of positive components, peak duration, terminal duration, the 65% and 75% cuts and the whole support are separate readouts. Neither a 2D image nor a large single component establishes fusion.
* `screen.csv` contains per-run tests, maximum deviations and final values. `budget.csv` contains ten-minute counts, fluxes and persistence. `zoning.csv` compares hourly material-frame organization. `timecourses.csv` includes the detailed queue, exposure, packing and flow ledger. `balance.json` provides the interactive comparison. Count and fluid conservation are checked separately.
* The two-hour interventions use F, P and M equal to 301. One prevents HEV arrest, one removes S1PR1 sensitivity, and one removes only the direct conductance multiplier from the legacy cell-exit hazard while retaining fluid coupling. Compare each with its respective two-hour baseline. These are mechanistic model checks. A single trajectory cannot identify a unique cause or a population effect size.
* An additional 18-hour run keeps F, P and M at 301 and changes the boundary stream to 302. Compare its first six hours with the corresponding 301 run. Report this trajectory separately. The descriptive file `long-intervals.csv` breaks each lineage's net change into admitted and captured cells in three successive six-hour windows. Sinus exposure divides cell-seconds at accessible sinuses by total cell-seconds for that lineage and window. Exits per sinus hour divide captures by the same exposure in hours. This rate is undefined without exposure. Neither quantity measures an individual cell's completed transit time.

## Mechanisms and assumptions

### Why the legacy boundary loses cells

A candidate count proportional to the initial tissue population was sampled every step. Each candidate received at most 18 placement proposals near one HEV branch. Unsuccessful proposals did not subtract existing residents. They reduced the number of admissions. A separate cap inhibited admission at high counts. A T or B cell in a sinus voxel could exit as soon as it arrived. The rate included a nonzero intercept even at zero S1PR1 drive and was multiplied directly by local LEC conductance, in addition to hydraulic coupling. The code had no explicit entry delay or recovery of egress competence. The old length clamp of 0.99 to 1.16 imposed a relative volume floor of 0.970299. This explains equal terminal volumes across trajectories with different retained populations.

### Arrival and diapedesis

The effective HEV surface is the sum of cylindrical lateral areas along the HEV centerlines, scaled by current linear deformation. The 252 µm model starts at about 2,667 µm². Poisson candidates arrive at 0.16 per effective µm² per hour, multiplied by the traffic and entry controls. Circulating blood is represented as a reservoir. The default candidate B fraction is 0.36. Branch selection is area weighted. Neither candidate count nor passage depends on an error in a target lymphocyte population.

The CD62L–PNAd and integrin arrest cascade is coarse grained into a PNAd availability factor, a maximal capture fraction of 0.85, and saturable local CCL21 and CXCL12 cues. Both signals are sampled at a point on the selected HEV. Their coefficients differ by lineage. Receptor sensitivity and the R7 block modify the cue. The half-response in model units is 0.16. The model does not resolve individual rolling bonds, transmigration mechanics, DC-dependent HEV differentiation, or a circadian clock.

Each branch has finite waiting space, one pocket place per 50 effective µm² rounded up. Candidates wait 30–150 s before their first placement attempt, retry every 20 s after failed local clearance, and expire at 480 s. Steric rejection during correction is recorded separately. Candidates in transit are outside the reported tissue count. The following identities hold at each observation.

```text
tissue = starting tissue + admitted - captured
arrested = admitted + waiting + expired + overflow + returned
T = starting T + admitted T - captured T
B = starting B + admitted B - captured B
```

### Sinus passage

The generated sinus network defines an accessible voxel set. It approximates cortical and medullary access and has no resolved transendothelial trajectory. Only lymphocytes at these sites can attempt passage. The extracellular S1P field feeds receptor binding, surface availability and downstream Egress activity. CCR7 signal and activation oppose exit. Initial residents are assumed S1PR1 competent. A new arrival recovers competence with elapsed time. A failed capture leaves the cell in the tissue.

```text
competence = (1 - exp(-age / 2700 s)) / (1 + 4 × activation)
hazard = k × competence × Egress / (0.15 + Egress) / (1 + 1.25 × R7)
P(attempt) = 1 - exp(-hazard × traffic × exit × dt)
P(capture | attempt) = Q / (Q + 500 µm³/s)
```

The conditional rate constants are 0.00094/s for T and 0.00068/s for B. Q is nonnegative efferent flow at the reduced scale. Zero flow gives zero capture in this boundary approximation. Only captured cells leave the ledger. Hydraulic conductance still changes the solved flow. The global outflow term is a proxy for local sinus velocity. The T-cell retention mechanism is extrapolated to B cells with separate effective sensitivity and encounter kinetics. Activation is a proxy and does not implement CD69 biochemistry.

The rates were chosen using the order of magnitude of mouse transit times, simulated HEV area, earlier simulated sinus exposure and typical receptor signals. They are exploratory assumptions. A successful short run cannot independently validate these constants. Person-time divided by exits estimates inverse observed turnover in hours. Censoring prevents interpreting that ratio as a mean completed residence. This reduced open system excludes afferent cellular traffic, systemic recirculation, birth, death and net changes in resident DC, macrophage or stromal counts. Soluble release and vessel-wall responses continue.

### Mechanics

The sum of spherical agent volumes divided by current accessible material volume gives the effective packing fraction. In the packet model the material volume and cell volumes are in consistent representative units. The reference fraction of 0.40 is based on the model's packing density, type proportions and diameters. It serves as a constitutive reference derived from model inputs.

```text
u = log(V / Vref)
du/dt = elastic × [packing / 0.40 - 1 - 1.6 × (FRC tension - 0.065) - 1.05 × u] / 300 s
length scale = reference length scale × exp(u / 3)
```

Pressure from packing, network traction and capsule recoil set the deformation. Exponentiation preserves positive volume. The update has no upper or lower volume clamp or population reset. Solute dilution uses the old and new volumes. The reference shape deforms isotropically. This approximation omits capsule anisotropy and a separate interstitial fluid compliance. Fluid influx, efferent outflow and blood uptake are a quasi-steady fluid budget. Those three numbers are not cell counts.

## Spatial interpretation

At each hour, the replay ranks lymphocytes by the radius in the inverse-deformed capsule geometry. It compares B fractions in the inner and outer thirds by rank and the mean radius difference between B and T cells. A descriptive null shuffles the type labels 199 times at fixed positions and counts. It preserves global composition but destroys spatial autocorrelation. It measures departure from random mixing within one run.

T-rich components use the same 32 µm radius, at least 50 target cells, 70% local fraction and at least 14 probes as the B component assay. The largest T component share measures connectedness among T-rich probes. The FDC co-location readout assigns an FDC-like node to the nearest tissue probe and asks whether that probe lies in a large B-rich component. FDC-like states can arise throughout the FRC network through local B contact, LT and TNF feedback. TRC states are graded. The generated tissue lacks a measured MRC lineage map, complete interfollicular boundaries, a reconstructed sinus floor and mature reticular niches. Local sorting can therefore coexist with misplaced, joined or transient B-rich components. Thresholds, support, time and a projection through the full depth can all change the visual impression.

The PBS Visium analysis uses one mouse control section from [GSE173778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173778). It contrasts log1p normalized mean expression for Cd79a, Cd79b, Ms4a1 and Cd19 with Cd3d, Cd3e and Trac. Report Spearman correlations with independent marker genes and the mean contrast at adjacent spots. Measurements are mixtures, can share expression sources and are spatially correlated. No spot position enters the emergence run. Nonspatial priors in the model come partly from the same study. This section supports directional comparison only.

Resting primary follicles can exist without a germinal center. The activation proxy lacks clonotype-resolved antigen recognition, cognate Tfh–B selection, BCL6-dependent state changes, proliferation, AID-mediated mutation and recycling between CXCL12/CXCR4 and CXCL13/CXCR5 niches. A GC is outside the model's observable states, including under the optional antigen pulse. A zero activation trace and a missing GC score have different meanings.

## Evidence used

| Study | Model implication and scope |
| --- | --- |
| [Mionnet et al., Blood 2011](https://doi.org/10.1182/blood-2011-07-367409), reviewed in [Hennigs et al., Cells 2021](https://doi.org/10.3390/cells10102712) | HEV pockets can temporarily retain lymphocytes before parenchymal entry. Pocket numbers, retry times and placement rules here are assumptions. |
| [Druzd et al., Immunity 2017](https://doi.org/10.1016/j.immuni.2016.12.011) and [Simmons et al., eLife 2019](https://doi.org/10.7554/eLife.41239) | Mouse homing and egress involve CCR7 and S1PR1. Endothelial S1P, DC localization and HEV integrity are coupled. The baseline averages over clock phase and fixes PNAd availability. |
| [Grigorova et al., Nature Immunology 2009](https://doi.org/10.1038/ni.1682) and [Pham et al., Immunity 2008](https://pubmed.ncbi.nlm.nih.gov/?term=Pham+S1P1+receptor+signaling+overrides+retention) | Sinus probing, S1PR1-dependent passage, fluid capture and competition with retention motivate the two conditional events. |
| [Cruz de Casas et al., Nature Reviews Immunology](https://doi.org/10.1038/s41577-023-00965-8) and [Mandl et al., PNAS 2012](https://pubmed.ncbi.nlm.nih.gov/?term=Mandl+quantification+lymph+node+transit+times) | Transit varies by subset. The review describes a broad range around 6–24 h. The model pools naïve T subsets. |
| [Assen et al., Nature Immunology 2022](https://doi.org/10.1038/s41590-022-01257-4), [Horsnell et al., Nature Immunology 2022](https://doi.org/10.1038/s41590-022-01272-5) | Mouse homing blockade, lymphocyte pressure, stromal mechanics and resistance motivate a pressure–traction balance. The two-hour intervention tests the direction of a response reported at 24 hours. |
| [Jafarnejad et al., Lymphatic Research and Biology 2015](https://doi.org/10.1089/lrb.2015.0028) | Lymph flow and exchange with blood motivate separate fluid and cellular ledgers. |
| [Rodda et al., Immunity 2018](https://doi.org/10.1016/j.immuni.2018.04.006) and [Jarjour et al., JEM 2014](https://doi.org/10.1084/jem.20132409) | Stromal heterogeneity and MRC lineage restrictions limit interpretation of local FDC scores. |
| [Stebegg et al., Frontiers in Immunology 2018](https://doi.org/10.3389/fimmu.2018.02469), Figures 1 and 2 | Primary follicle organization, antigen-dependent T–B encounter and the light/dark zone selection cycle require distinct endpoints. |
