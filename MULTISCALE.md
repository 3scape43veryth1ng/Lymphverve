# Mouse lymph node multiscale study

Lymphverve was created by Hyeonjun Jeon (KAIST).

In **Recirculation**, select **Multiscale · v13**. Use **Circulation & physics** to choose the number of receiving nodes, splenic route, transport step, tip growth, small-molecule advection and kinase mobility. **Supply and signaling** controls precursor supply, HEV arrest, egress, local support and remodeling. A recorded experiment opens if the build contains a study. A browser worker can also run a new experiment locally. Save the current trajectory before changing runs. Detailed trip histories are available in raw study files and completed local runs. The playback bundle contains selected snapshots.

## What a return means

The earlier model recycled a finite population into a single destination. The fraction of HEV admissions with prior visits counts the same individual repeatedly, includes residents already there at initialization, and grows with the observation window. It is unsuitable as an estimate of a mouse homing probability.

The new ledger reports three different quantities.

* **Repeat / entries** divides repeat admissions by all successful HEV admissions across the run. An ID that leaves and re-enters ten times contributes ten trips. Each daughter begins a new tissue residence with its own ID. Its clone may already have a history.
* **Direct / next** asks what fraction of resolved trips reached the index LN as their next organ. The first visit to another LN or the spleen resolves a trip as indirect. The denominator omits unresolved trips. Rows for other LN and spleen in the event ledger give first detours for trips that eventually returned.
* **Fixed-window return** follows each unique ID from its first observed exit. It includes all IDs with a full 6, 24, 48 or 72 hours of calendar follow-up, including IDs that die before returning. It counts one success at most per ID and window. A cell can pass through another organ before its return.

A single 252 µm node is spatially resolved. Up to 31 other LN compartments and a spleen exchange individual IDs through a common finite blood pool and a calendar of pending returns. Other nodes receive T and B cells at hazards 0.10 and 0.083 per circulating cell per hour per node. Exponential residence has mean 15 or 18 h plus 90 min in transit. Spleen entry uses 0.34/h with 4 h mean residence. Death in a peripheral organ is accounted for on release. Peripheral compartments start with Poisson draws around rate times residence. Production and initial precursor pipelines scale by 1 + 0.7 times the number of extra nodes + 0.4 times the spleen switch. These are reduced-scenario assumptions, independent of cell deficits. Varying node number changes initial pools and supply as well as routing. The eight-node scenario is not a census of the mouse lymphatic system.

The [earlier circuit](RECIRCULATION.md) supplies the index-node HEV, IL-7, BAFF and capture laws. Expression-weighted CD62L entry and S1PR1 competence now differ across sampled profiles. A separate [post-luminal experiment](https://doi.org/10.26508/lsa.202101086) adds 1–4 min after the initial 1–2 min wait and fourfold sampling weight at shared DC-adjacent FRC sites. Both are hypotheses. The overall timeout remains eight minutes. The count of eligible HEV encounters, arrested cells, expired waits, admissions and time to first positive sinus access are separate. First contact uses a distance-dependent weight. Conditional medians can be censored. The 24 h contact cohort includes death without contact as a failure.

## Engines and units

| Calculation | Two-second model | Single pool, v12 | Multiscale, v13 |
| --- | --- | --- | --- |
| Cell movement | Continuous coordinates, forces, noise, contact and overlap correction every 2 s | Random local swaps on 5,256 material sites each minute | Same exclusion rule with profile-specific sensitivity, GPR183 cue and state-dependent preferences |
| Hydraulics | Steady Stokes–Brinkman pressure plus vascular exchange, refreshed every 30 s | Same pressure solver each hour | Same hourly solve with new branch permeability and local pressure effects |
| Extracellular transport | Explicit face fluxes with adaptive substeps, matrix exchange and uptake | Local stromal kernel biased by flow | Six soluble fields, line-implicit face fluxes and a short-range component |
| Signaling | Reaction network every 2, 10 or 20 s, default 20 s | Effective states every 5 min | Profile-weighted responses, synthetic specificity and provisional cell states every 5 min |
| Boundary | Open reservoir | One finite pool | Finite multi-organ routing |
| Primary use | Short mechanics and receptor perturbations | Reproduce the former circulation study | Multi-day transport, redistribution and sensitivity tests |

The three models are separate approximations. The long model uses the same capsule and vessels and a deforming material frame. Mechanical relaxation responds to packing, tension and recoil every minute. It excludes independent nonaffine motion of individual stromal fibers. The initial physical positions can be matched using the anatomical option. Run the paired one-hour check before assuming interchangeability.

### Reducing molecular cost

The pressure solve uses the staggered Stokes–Brinkman discretization in mouse/flow.js with geometry, Darcy drag and linear vascular sinks. It assumes low Reynolds number. For each species k, transport approximates

    ∂cₖ/∂t = −∇·(u cₖ) + ∇·(Dₖ ∇cₖ) + qₖ − λₖ cₖ

Volume dilution and sinks are split from conservative face transport. Backward Euler tridiagonal line solves reuse coefficients until the next pressure refresh. Soluble species are CXCL13, CCL21, IL-7, BAFF, an oxysterol cue and a soluble antigen. Spatially constant diffusivities scale with inverse viscosity. They represent effective Brownian dispersion in tissue. Adding independent random jumps to the same concentration field would double count this part of the flux. Near-field interactions still use a flow-biased kernel. Soluble signals and local cues jointly influence movement and survival. Concentrations are relative units. Diffusivity, decay, receptor scales, axial splitting error and the approximation of matrix-bound ligands require further calibration. A small face-balance residual only verifies mass transport inside the split step.

The kinase inventory has 547 entries. The release uses 136 verified mouse AlphaFold Cα models. Offline OpenMM pilots use native contacts, repulsion, screened charge and Langevin integration for 250 steps of 0.005 ps. Stokes–Einstein mobility estimates are summarized from the sampled structures. For each reference cell, the available log-expression weights combine the heuristic 1 − exp(−6D·0.05 / 3.3²), with D in µm²/s, two prior weight units and neutral shrinkage for missing coverage. The resulting factor multiplies a local receptor-to-ERK response. This is a sensitivity experiment. The 1.25 ps pilot cannot determine binding, phosphorylation, specificity, catalytic rates or equilibrium mobility. The optional neutral setting removes this factor. No predicted kinase is transported as an extracellular chemokine.

## Atlas and spatial inference

The reference library is built from GSE173778 control singlets in batch 2. It samples measured profiles with replacement within lineages. Barcode identity refers to a measurement. Simulation IDs stay distinct. CD4, CD8 and mature B profiles govern motility, survival and signal weighting. Fixed macrophages and DCs also receive annotations. The DC subtype modifies local presentation. Stromal states use Rodda profiles. Gene dropout is retained. Cell numbers in this reduced geometry do not reconstruct an individual mouse.

**Visium** projects the PBS section onto normalized x and y coordinates. An initial B score uses Cd79a, Cd79b and Cd19 against Cd3d and Trac, spatial smoothing and peripheral weighting. The score ranks starting positions and is then discarded. This 2D projection does not resolve depth. Ms4a1 and Cd3e are held out for a consistency check on the same section. A rotated view provides an orientation comparison. The two MS sections test marker concordance only. The **Anatomical** option initializes three cortical maxima. The **Mixed** option has no initial zone scoring. The initial and updated T–B interface uses a local B fraction from 0.30 to 0.70 with at least four occupied neighbors. An IFZ candidate is a cortical T-enriched gap flanked by two sufficiently separated FDC-like directions. These readouts do not attract cells. The oxysterol response uses anatomy and reversible stromal states.

**Visium + GC seeds** starts with up to two local groups of GC B-like and Tfh-like cells and archived antigen. This condition carries immune history. A resting, antigen-naive tissue has no seeded germinal centers. The optional GC neighborhood readout requires at least ten GC B-like cells connected within 16 µm and an FDC-like node and Tfh-like cell within 22 µm. A positive readout cannot establish dark and light zones or affinity maturation.

TCR and BCR specificity is a synthetic clone class, with a shared antigen index for linked recognition. A default of 32 classes deliberately enriches reactive clones. The sparse control uses 1,024. DC proximity and presentation license CD4 responses. Local presentation by a cognate B cell enables a Tfh-like transition. B-cell antigen capture and cognate help support entry into the GC B-like state. Stored antigen, clone affinity and local help enter stochastic survival and selection. Selected cells may become plasma-like. Daughters retain clone IDs. A scalar affinity perturbation at GC-like division is a proxy. Sequences, peptide processing, actual somatic mutation, antibody production, and terminal differentiation are unresolved.

The inspector separates three levels of evidence. The library stores 30 measured log1p counts per 10,000. The simulator emits 16 relative response scores. A ridge model trained within measured cell types estimates 35 additional RNA targets from disjoint marker inputs. The conditional projection perturbs measured inputs by a fraction of one training standard deviation, bounded by training maxima. It is read-only. Batch 3 errors compare predictions using observed marker inputs against type means. They cannot validate simulated time-dependent gene expression or cell fate. A proper transition test needs independently sampled time points, lineage or clone linkage, matched perturbations and held-out mice.

To substitute data, open **Circulation & physics** and choose a local JSON library. Match the genes in v13/profiles.json in order. Each profile is an array containing a unique barcode, a supported label, mobility proxy, coverage fraction and nonnegative log-expression values. Use 0 coverage if structure mapping is missing. Include CD4, CD8, B, cDC1, cDC2, mDC and Mac. Each spot is an array of scaled x and y in [−1,1] and B enrichment in [0,1]. The Rodda panel and regression remain the bundled references. Custom data stay in the local worker and can be included in saved trajectories. Keep exports private unless cleared for sharing.

## New emigrants and pseudotime

The web form starts with **Early naive profiles** for new experiments. The first two headless study arms (rest, pulse) and all historical controls preserve unfiltered supply. Use **earlyRest** and **earlyPulse**, or set `early: 1` in a direct engine call, to enable the new source and its recording. All four main arms use the same four FRC seeds. Starting residents, pre-existing circulating cells, cell counts and HEV geometry are unchanged by the source switch. The random draw for the early subset uses its own stream after determining the subtype. Each source cell receives one reference when it first encounters the index HEV. A failed attempt, a detour or a subsequent visit never redraws that reference. Outside the index node, activation, effector, signal and cycle variables relax. No explicit peripheral priming is simulated. A daughter has its own simulation ID and inherits the parent's reference, clone and current responses.

The first passage of a new thymus or marrow emigrant and a first visit by an old circulating cell are distinct. Marrow cells pass through an upstream transitional selection proxy. The atlas contains mature B, CD4 and CD8 labels, with no measured cell age or recent-emigrant label. Sampling an early mature profile approximates the supply of resting lymphocytes after selection. It does not reconstruct bone marrow development or recent thymic maturation.

[Haghverdi et al.](https://doi.org/10.1038/nmeth.3971) motivates a diffusion-distance readout. The implementation is a reduced, lineage-specific approximation. It fits CD4, CD8 and mature B separately using singlets in GSE173778 PBS batch 2 and MS batch 0. No identifiers from MS batch 0 enter the baseline profile pool. PBS batch 3 and MS batch 1 are reserved for projection checks. Only the control section is used for placement.

1. Map each log-normalized value x to x/(1+x). The first module averages Sell, Ccr7, Il7r and S1pr1 in T cells, or Sell, Tnfrsf13c, S1pr1 and Bcl2 in B cells. The second averages Cd69, Irf4, Icos, Pdcd1 and Ifng. The third averages Mki67, Bcl6, Prdm1 and Aicda. A completely undetected panel has no coordinate.
2. Quantize the three modules on a 25 × 25 × 25 grid. Fit a density-corrected Gaussian diffusion kernel (width 0.105, density exponent 0.5) on occupied grid locations. Use up to eight nonconstant eigenfunctions weighted by λ/(1−λ). Resting anchors are PBS cells in the top decile of the first module with both other modules undetected. Measure distance to their mean diffusion coordinate, scale by the 99th percentile and clip to [0,1]. Cache a ten-neighbor inverse-square interpolation for the browser. These distances can be noisy, especially for sparse B profiles.
3. For new emigrants, require two or more detected resting markers and no detected response or differentiation markers. Draw with replacement from the lower half by root distance within each eligible subtype, including ties. This gives 120 CD4, 80 CD8 and 133 B reference profiles. A zero count can also reflect dropout. A custom library must provide eligible cells of all three types or use unfiltered supply. Custom early profiles use the original diffusion map.
4. At recording time, project the changing simulated activation, cycling and differentiation scores relative to each cell's measured starting module values. The projection in v13/pseudotime.js is a heuristic. Pseudotime can increase or decrease and has no time units. Its numerical value does not force differentiation. The early reference does affect receptor sensitivity, survival, movement, homing and kinase weighting. Only the signaling model updates the cell state. The baseline barcode stays attached.

Select **Pseudotime** in the color menu, click a lymphocyte, or use **Cell trajectory** to select an example. The example selection favors a large change and is unsuitable for population estimates. The chart uses physical elapsed hours. An absent cell has a gap. **Export cell CSV** includes recorded visits, coordinates, parent and clone IDs, elapsed minutes, anchor, projected pseudotime and scores. Read `details` columns 10–13 (zero-based) as anchor, projection, parent ID and current HEV entry minute. Null entry time indicates an initial resident or local division. Full early runs include `tracking.arrivals` with ID, subtype, source, number of previous residences, minute, profile index, state, anchor and current projection. Each in-tissue pair in transition-pairs.csv requires the same ID and visit at consecutive six-hour frames. A transient state between frames may be missed.

### Independent checks and their limits

The marker panels Tcf7/Lef1/Klf2 and Ighd/Fcer2a/Bach2 are excluded from the diffusion fit. The held-out rank correlation with the mean of these markers tests resting-state ordering. It cannot verify age or lineage direction. For an additional challenge comparison, v13/concordance.py uses the following exploratory tests.

* Compare each MS batch against the same held-out PBS batch 3 within pooled CD4 and CD8 T cells, and separately in mature B. Compare signs of changes in mean log-expression against the change in mean model score between earlyPulse and earlyRest at 48 and 168 hours. The 14 RNA markers exclude pERK and pAKT.
* Within each MS section, correlate normalized marker expression with the Ms4a1 versus Cd3e B-enrichment score. Compare correlation signs against the local B fraction and marker scores among the nearest 25 lymphocytes at projected positions on a simulated central slab. The physical section coordinates are not registered across animals.
* Require the same nonzero sign in both measured samples and all four model seeds to call agreement. An opposite sign in all four counts as disagreement. Ties, inconsistent signs and undetected signals are marked unresolved. The generic pulse does not reproduce the MS exposure, sampled times or cell composition. MS batch 0 also contributes to the diffusion map. These are descriptive contrasts and cannot establish a true transition rate. A transition study needs matched stimuli, time courses, animals held out from every fitting step, and lineage or receptor links.

## Benchmarks and sources

[Druzd et al., Immunity 2017](https://doi.org/10.1016/j.immuni.2016.12.011), Figure 4, reports LN half-lives after transfer at ZT5 and ZT13. CD4 and CD8 values were 9 and 12 h. B values were 13.5 and 16 h. The model selects entrants over two hours who are still in the same visit at the end of that window. It follows their original visits for 24 h. Later admissions are excluded analytically. The model does not administer antibodies or simulate a clock. Daily windows from the same simulation are repeated observations, not independent animals. These values concern post-entry retention, not HEV passage or first sinus contact.

[Mandl et al., PNAS 2012](https://pubmed.ncbi.nlm.nih.gov/?term=Quantification+of+lymph+node+transit+times), [Cruz de Casas et al., Nature Reviews Immunology](https://doi.org/10.1038/s41577-023-00965-8) and [Grigorova et al.](https://doi.org/10.1038/ni.1682) inform cell transit, interfollicular cues and egress. [Kataru et al.](https://doi.org/10.1016/j.immuni.2010.12.016) informs regression. [Stebegg et al.](https://doi.org/10.3389/fimmu.2018.02469) describes germinal centers. See [source terms](THIRD_PARTY.md) for GSE173778, GSE112903 and the [Sheridan Xenium study](https://doi.org/10.5281/zenodo.15871881). A 2D distance to an annotated LEC in immunized tissue differs from a 3D sinus-wall clearance. Neither measures time to first contact.

## Reproduction

Use Node 24, Python 3.10 or newer and v10/requirements.txt. Use a fresh output location. The source bundle includes the reduced profiles and readout. Recorded trajectories are distributed separately.

```sh
npm ci
npm test
python3 v13/sweep.py --controls --jobs 4
node v13/audit.js
node v13/portal-study.js
node v13/benchmark.js
node v10/experiment.js 301 301 401 60 private/fine baseline v12/short.json
node v10/experiment.js 302 301 401 60 private/fine baseline v12/short.json
node v13/short.js
python3 v13/checks.py --fine private/fine
# Run v13/concordance.py after building the optional reference statistics below.
npm run build
```

The optional regeneration step expects the public input files with the checksums in atlas/provenance.json. Retrieving the full Xenium table is optional. Pass an updated validated coordinate library to v10/molecular.py with --models to extend structural coverage.

```sh
python3 v10/reference.py private/sc.rda private/sc.h5ad
python3 v10/molecular.py private/molecular.h5 --genes all --platform CPU
python3 v13/atlas.py private/sc.rda private/st.rda private/molecular.json --xenium private/meta.gz
python3 v13/readout.py private/sc.h5ad
python3 v13/trajectory.py private/sc.rda private/st.rda
python3 v13/concordance.py
```

The audit checks each lineage ledger, pre-challenge matching, sensor replay, duplicate IDs, new branch ancestry and transport residuals. Results in v13/results include summary, hourly, traffic, revisit, retention, registered, wall, challenge, gc-neighborhoods, checks, portals and benchmark CSV files. Rebuilding the profile library also writes expression, spatial, kinase coverage and optional Xenium checks. The bulk of runtime is CPU work. A worker keeps the offline interface responsive. No persistent GPU simulation is required.
