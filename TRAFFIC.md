# Human lymph node traffic and spatial persistence

**Lymphverve was created by Hyeonjun Jeon (KAIST).**

Version 16 tests whether restoring access to sinuses also preserves the initial organ. It recovered much of the simulated egress. Both admission rules failed to preserve the initial population, volume and zonation. The experiment identifies a numerical and anatomical bottleneck in Lymphverve. It does not estimate a healthy human egress rate.

## Why outflow fell in the previous volume

[The paired replay](v16/diagnose.js) used the previous anchored section and anchored volume, identical initial row and barcode draws, seeds 301–303, and six simulated hours. Mean exits fell from 14,282.7 to 4,010.3 (−71.9%). Mean arrivals were 19,522.7 and 19,564.3. Initial entry rates cannot explain this difference.

* The old section used the smoothed LYVE1, PDPN and PROX1 field L as a continuous access weight. Expression spread over a spot can reflect several cell types.
* The previous 3D gate used exp(−(d/460)²) × (0.25 + 0.75 L), where d was distance in µm to sampled sinus, medullary or efferent centerlines. The hydraulic rim alone did not open cell gates. Sparse centerlines and the change in spatial scale left distant cells with very low probability. The median distance over all voxels was 851 µm.
* On the **same 48,066 initially eligible agents** the mean gate fell from 0.3414 to 0.0841. The share above the historical visit-reporting threshold of 0.45 fell from 25.97% to 3.43%. That threshold never triggered exit. Expected exits in the first minute fell from 39.29 to 9.68.
* Rescoring the entire section risk set immediately before each minute's exchange gave 14,281.5 expected exits under the section rule and 3,612.6 under the 3D rule. Rescoring the volume risk set gave 16,246.7 and 3,936.9. Each comparison holds the current position, age, retention and competing loss fixed. It is a sum of conditional one-step probabilities. It cannot forecast population feedback over an independent trajectory.

The separate historical run with released priors had 3,999.3 exits at six hours. Use that run for comparisons to the new released volume.

## Evidence and assumptions

Literature was searched in the supplied full-text corpus and public manuscript, reference and atlas repositories. Direct Europe PMC search was unavailable on this instance. The links distinguish observations, mechanistic studies and modeling choices.

| Source | Relevant observation | How it enters the experiment |
|---|---|---|
| [HuBMAP human lymph node ASCT+B v1.4](https://doi.org/10.48539/HBM653.DWLS.438) · [table inspected](https://github.com/hubmapconsortium/hra-kg/blob/7950003fff8a837f252551eb777055cfd8186e6d/digital-objects/asct-b/lymph-node/v1.4/raw/asct-b-vh-lymph-node.csv) | Distinct trabecular, paracortical and medullary structures and HEVs. Paracortical and medullary LEC rows list overlapping markers. Some annotations are inferred. | Separate paths. An alternative access panel uses CD209, CLEC4G, CLEC4M, LYVE1 and MARCO on the same tree. |
| [Takeda, Salmi and Jalkanen, Trends Immunol 2023](https://doi.org/10.1016/j.it.2022.10.010), figures 1–2, box 1 and table 1 · [human HCA project](https://data.humancellatlas.org/explore/projects/5ee710d7-e2d5-4fe2-818d-15f5e31dae32) | Human trabecular invaginations, paracortical to medullary continuity, nodal site variation and competing PTX3/MARCO assignments. Mouse paracortical sinuses are more conspicuous. | Separate hydraulic and cellular eligibility. Neither the entire subcapsular surface nor every LYVE1 signal is considered an exit. The HCA project supplies context only. |
| [Xiang et al., Front Cardiovasc Med 2020](https://doi.org/10.3389/fcvm.2020.00052) · [manuscript inspected](https://github.com/sbooeshaghi/llmarkers/blob/ae98d494f63abc7e64467db1614fdb8fa692ca02/data/biorxiv/meca/fd4da487-6bfd-1014-9109-ef3323dd2b7b/manuscript.md) | Human head and neck LN staining associated CD36-high LYVE1-positive Ptx3-like cells with MARCO-positive CLEC4M-positive LECs. The manuscript reports detection in four of seven nodes. | Relative, uncertain branch weights. These samples do not supply a universal branch count or inter-vessel distance. |
| [Human PNAd binding, J Cell Biol 1991](https://pubmed.ncbi.nlm.nih.gov/1712790/) · [abstract inspected](https://github.com/AlexandrosManos/CS-463/blob/f830e4f09c5078b07dc166a196e2d35fb5a7c878/dataset/MedicalCollection/09/2289069.nxml) and [Cruz de Casas et al.](https://doi.org/10.1038/s41577-023-00965-8) | L-selectin binding and sequential chemokine and integrin-dependent entry. PNAd is a carbohydrate epitope. | Distinct candidate, rolling and arrest steps. Neither CHST4 counts nor SELL RNA directly measure functional binding. |
| [Gong et al. 2013](https://doi.org/10.1016/j.jtbi.2013.06.016), figure 2 and [Grigorova et al. 2010](https://doi.org/10.1073/pnas.1009968107) | PNAd and LYVE1 proximity in nonhuman primate sections, with related mouse observations. | A subset of endpoints lies near HEVs. This is explicitly an animal-informed geometric hypothesis. |
| [Grigorova et al. 2009](https://doi.org/10.1038/ni.1682) and [Matloubian et al. 2004](https://doi.org/10.1038/nature02284) | Mouse work on probing, S1P1-dependent crossing, return and capture, and T and B lymphocyte egress. | Separate stages. Parameters, particularly B and NK kinetics, remain exploratory. |
| [Chen et al., human CD69–S1PR1 structure](https://elifesciences.org/articles/88204) · [manuscript inspected](https://github.com/OpenEvalProject/evals/blob/c49b033adfda445d849d0532d6d1eabb11558f30/manuscripts/elife-88204/v2/manuscript.md) | Human proteins support agonism followed by receptor internalization and loss of gradient sensing. | CD69 reduces effective surface responsiveness. This coarse response does not resolve molecular trafficking. |
| [Stebegg et al. 2018](https://doi.org/10.3389/fimmu.2018.02469), [Green et al.](https://doi.org/10.1038/ni.2047) and [Moriyama et al.](https://doi.org/10.1084/jem.20131666) | GC confinement, S1PR2, Tfh help, adhesion and selection. | These delineate missing GC mechanisms. S1PR1 alone cannot validate a germinal center. |

## Computation

[Study preparation](LOCAL_NODE.md) describes the underlying 53,275 Tabula Sapiens LN metadata records, the 225-cell measured RNA subset and the distinct 10x Visium section. The full study borrows matching profiles for 48,232 initial agents. Positions are hypotheses. These are neither matched donors nor a whole organ census. Agent density and marker scores have no calibrated conversion to human tissue density or concentration. A 292 µm voxel cannot resolve a cell-wall encounter. The full study uses one synthetic anatomy and three stochastic initializations. They are not biological replicates.

[Access preparation](v16/access.py) matches all 3,991 section barcodes against 4,035 measured libraries. It uses library-normalized log counts, smooths on the original slide, and scales by a within-slide 99th percentile. Only 72 spots detect PTX3 and 77 detect CHST4. The primary score combines PROX1, FLT4, LYVE1 and PDPN with PTX3, NRP2 and CD36, downweighting CLEC4M, MARCO and CLEC4G. The 2D to 3D transfer uses the original ranked XY match. It does not recover depth. Marker panels can include macrophages and fibroblasts.

Twenty blind endpoints favor locations near existing HEVs and 64 more favor uncovered cortical tissue. Each connects to the growing drainage tree. Ten radial trabecular paths enter the hydraulic mask. All counts, radii and length scales are scenarios. The old centerlines remain. Exits depend on sampled distances to paracortical and collecting paths. The efferent outlet alone no longer supplies tissue gates. Median distance falls to 413 µm overall and from 805 to 292 µm at the 316 HEV candidate voxels. Only 24.7% of these candidate voxels are within 200 µm, compared with 5.1% previously.

The existing graph approximation to viscous/porous flow is solved again on the changed hydraulic mask with vascular exchange. Its steady mass residual is below 1e−12, and maximum CFL is 0.106. Pulse-averaged flux is precomputed. Bulk scale and perfusion adjust rates during the run. Local absolute edge throughput serves as a capture proxy. There is no intraluminal cell trajectory to the efferent or fully remeshed flow solve at each minute.

[Traffic implementation](v16/traffic.js) runs in the same one-minute loop as 3D motion. The five-minute tissue update changes bulk scale, load-dependent transport factors and stromal sources. The previous initial cell number and stress-free volume enter the constitutive stress law. The experiment uses no restoration of counts, lineage quotas, correction of an entry deficit, positional resetting or volume clipping.

1. The previous Poisson opportunity scale depends on the initial supply pool. CCL21 and DCs modify the HEV weights. An ACKR1, CHST4 and CD34 panel reweights sites. SELL with a PNAd scenario multiplier mediates rolling. Local CCL21, CCR7, ICAM1/VCAM1 and ITGAL/ITGB2 scores influence arrest. Afferent DCs enter separately and recruited DCs have an assumed 48-hour mean lifetime. Other non-lymphoid residents and plasma cells lack complete turnover.
2. The earlier simulation counted drawn HEV candidates as successful entries. Applying additional probabilities to that same opportunity scale can under-supply the node. Earlier template weighting also includes homing genes. The previous HEV rule is retained as a control with the new exit machinery. Blood concentration, endothelial surface, dwell time and absolute attempt intensity need independent measurements.
3. Two unresolved access weights use Gaussian distance decay after a radius allowance. They combine as 1 − (1 − cortical) × (1 − collector). Default width is 260 µm. Contact opportunity depends on speed, matrix permissiveness and access. Bound T cells cannot probe. An agent pauses while probing and while in the sinus. Probe withdrawal and return from the sinus are distinct.
4. A local two-compartment steady balance uses relative SPHK1, SPHK2 and SPNS2 supply, luminal washout, leak, and SGPL1/PLPP3 tissue loss. The response is the difference of saturating occupancies across the interface. Values are relative. The lipid concentration was never measured. S1PR1/KLF2, CD69, contact signal and recovery after entry with an assumed 90-minute time constant affect crossing. Initial tissue agents start recovered. Basal competence allows for RNA dropout. In the measured subset, S1PR1 is detected in only 35 of 225 cells.
5. Flow capture removes cells. Zero flow prevents capture but leaves probing and crossing possible. BAFF or IL-7 exposure modifies the separate tissue loss hazard. Cells already in a sinus are still included in totals until an exit. Disabling a pathway tests code behavior and cannot establish human necessity.

## Results

### Six-hour controls

All values are means across seeds 301–303. Only HEV arrivals appear in the second column. Totals also include afferent DCs and losses.

| Released model | HEV arrivals | Lymphatic exits | Final agents | Volume / initial |
|---|---:|---:|---:|---:|
| Previous 3D | 17,428 | 3,999 | 66,722 | 1.102 |
| Updated sinuses and previous admission | 17,554 | 12,643 | 58,196 | 1.040 |
| Updated sinuses and staged admission | 7,402 | 11,859 | 48,852 | 0.966 |
| Same with paracortical gates closed | 7,188 | 3,781 | 56,681 | 1.027 |
| Half paracortical availability | 7,212 | 8,276 | 52,239 | 0.993 |
| Half search width, 130 µm | 7,265 | 4,824 | 55,743 | 1.020 |
| Shared LEC panel on the same tree | 7,317 | 12,272 | 48,352 | 0.962 |
| No S1P source or no S1PR1, separate runs | 7,313 | 0 | 60,599 | 1.056 |
| Zero flow | 7,360 | 0 | 60,644 | 1.056 |
| PNAd multiplier zero | 0 | 11,385 | 41,917 | 0.906 |

There were 71,535 probes, 18,100 crossings, 5,906 returns and 11,859 captures on average with staged admission. Some cells remained in transit. These are event counts with repeat attempts. The 50% access setting happened to approach initial bulk values at six hours. That observation neither identifies the correct human parameter nor demonstrates long-term stability. The alternative panel changes weights on a tree built with the primary panel. Closing cortical gates also changes later CCL21 production through the lymphatic feedback term.

### Seven days

All six weekly runs continued for 10,080 one-minute steps. The starting cohort contained 53,275 agents, including 19,903 B cells and 21,302 T cells. GC-like counts are a subset of B. Day 7 outcomes follow.

| HEV rule | Seed | Agents | Relative volume | B | T | GC-like | Bulk maintained |
|---|---:|---:|---:|---:|---:|---:|---|
| Rolling and arrest | 301 | 25,622 | 0.6925 | 11,331 | 5,013 | 1 | No |
| Rolling and arrest | 302 | 25,280 | 0.6882 | 11,021 | 5,038 | 0 | No |
| Rolling and arrest | 303 | 25,651 | 0.6937 | 11,472 | 5,005 | 0 | No |
| Previous HEV rule | 301 | 70,836 | 1.1597 | 36,066 | 15,604 | 1 | No |
| Previous HEV rule | 302 | 70,467 | 1.1561 | 35,797 | 15,469 | 3 | No |
| Previous HEV rule | 303 | 71,108 | 1.1613 | 36,635 | 15,822 | 0 | No |

The staged model averaged 191,529 arrivals, 215,281 lymphatic exits and 4,006 other losses. The previous HEV rule with new sinuses averaged 464,475 arrivals, 441,022 exits and 5,925 other losses. The opposite signs of net population change show how strongly outcomes depend on the meaning of the original supply parameter. From day 5 through day 7 the staged runs drifted by only 0.15–0.28% of initial cell count per day. They stabilized provisionally near 48% of the starting count. None preserved initial homeostasis. All 294 released snapshots closed the cell ledger exactly. Maximum tracer balance error was below 1.1 × 10⁻¹⁴.

The first-day HEV cohort was followed for at least six days per entrant. With staged admission, mean seed-specific median times to first probe were 62 minutes for T and 100 minutes for B. Median times to capture from entry were 7.9 and 14.9 hours respectively. By 24 hours, 88.8% of T and 66.7% of B had exited. Loss competes with exit. The denominator includes non-exiting cells. These timings are from the simulation.

The seven-day probe rates were 0.573 per eligible T-cell hour and 0.286 per eligible B-cell hour. Crossings per probe were similar at 24.0% and 23.9%. The model assigns faster baseline T motion and uses speed again in contact opportunity. Access, movement and local placement are therefore plausible drivers of the difference. This comparison cannot independently validate the speed weighting. Both lineages leave.

With the previous HEV rule and updated exits the first-day cohort had median times to capture of 9.4 hours for T and 18.9 hours for B. The simulated 24-hour capture fractions were 83.4% and 57.6%. Admission therefore changes downstream residence as well as arrival counts.

| Condition | B-rich Dice | T-rich Dice | GC-like Dice | Mean B-rich component count | Mean original B-rich matches |
|---|---:|---:|---:|---:|---:|
| Initial | 1.000 | 1.000 | 1.000 | 9.0 | 9.0 |
| Staged, 6 h | 0.552 | 0.670 | 0.339 | 11.0 | 4.3 |
| Staged, 24 h | 0.292 | 0.199 | 0.026 | 2.0 | 0 |
| Staged, 7 days | 0.165 | 0.030 | 0.000 | 1.0 | 0 |
| Previous HEV rule, 7 days | 0.164 | 0.074 | 0.000 | 1.0 | 0 |

At day 7 every weekly run yielded one B-rich connected region, multiple unmatched T-rich islands and no qualifying GC-like focus. No initial component passed the one-to-one matching test at any of the three tested thresholds. At the primary threshold the mean largest B-rich component grew from 170 to 1,440 voxels with staged admission. A component can expand because its boundary crosses a relative threshold.

### Interpretation

An elevated local B fraction can arise as T cells depart. By day 7 the main run has lost nearly half of its B cells, despite one large connected B-rich component. The fixed enrichment criterion cannot distinguish physical fusion from loss of intervening T cells. Chemokine sources relax toward smoothed local occupancies. Repeated admission near a small HEV network and the erosion of distinct stromal sources can redistribute the tissue. No independent FDC niche maintenance or clonal GC selection is present. These are candidate causes of spatial failure.

The single measured GC-labeled profile has zero counts for S1PR1, S1PR2, BCL6 and AICDA in this subset. A zero count is ambiguous. The model does not add new GC-like templates via HEV, generate daughter cells, or model a complete FDC–Tfh selection cycle. Counts therefore cannot replenish. Even with S1PR1 disabled at six hours, mean GC-like counts stayed near 508 while their mean spatial correlation with the reference had dropped from 0.435 to 0.262. Blocking egress alone did not preserve organization. A healthy unstimulated node need not contain active GCs. The simulation evaluated persistence of a supplied initial signature only.

## Operational endpoints

All analysis is read-only. Thresholds were chosen for this exploratory analysis and have no clinical interpretation.

* Bulk maintenance requires both population and volume between 90% and 110% of start at all six-hour samples on days 5–7 and absolute linear drift at most 2% of the initial value per day over those 48 hours. A stationary depleted state can fail this criterion.
* Material voxels follow the bulk deformation. A local neighborhood counts the center plus half of each face neighbor. The minimum weighted total is 12. B and T regions require 55% of that total, separately. Plasma cells are excluded from the B numerator. GC-like foci require two weighted GC-like agents. Retain components of six or more face-connected voxels. A second calculation varies B/T thresholds to 50% and 60%, and GC thresholds to 1.5 and 2.5.
* Dice is twice the shared volume divided by the sum of the two volumes. A maximum-total-IoU one-to-one assignment matches components to time zero, retaining pairs with IoU at least 0.25. Mergers cannot count as many preserved follicles. Persistence requires Dice ≥0.50 and ≥50% of initial components matched throughout days 5–7. Labels are operational, including any fragmented T-rich regions.
* The separate correlations rBplasma, rT and rGC compare unsmoothed fractions with the projected section. The B correlation includes plasma cells for historical compatibility. No GC agents means correlation is undefined. A spatial overlap can still be zero.

## Reproduce and inspect

Run the setup in [README](README.md) and prepare the private RNA study. The tracked access file suffices for the app. Regenerating the fields requires the underlying count data. The research HTML defaults to the dense Tabula cohort and the measured subset remains available in the cohort selector.

```sh
python v16/access.py
npm run build:research
npm test
python v16/test_structure.py
python v16/reproduce.py --jobs 3
```

Open the offline results file `v16/results/Lymphverve-traffic.html`. The [driver](v16/reproduce.py) runs the two historical geometries and eleven released conditions for each seed. Long runs integrate 10,080 individual minutes. For one weekly replicate use `node v16/study.js 301 reference 10080`. In the app, select **Anatomy → Traffic**. Expand **HEV and sinus traffic** to change portal availability, S1P source, S1PR1 and PNAd. Choose **Sinus access** or **S1P contrast** in the color menu. Changing traffic mode restarts the experiment. Live sliders are interventions. The portal CSV captures current settings and cumulative counts. A fresh run with fixed parameters is required to reproduce a particular control.

The study outputs include matched conditional risks, daily cohort denominators and event fractions, exact lineage balances, portal stage counters, neighborhood sensitivity and decisions. The file names are `matched_gates.csv`, `cohort.csv`, `lineage.csv`, `portals.csv`, `structure.csv`, `timeseries.csv` and `decisions.csv`. Barcode-level and RNA source data stay out of the repository. Synthetic maps in the experiment bundle contain B, T, GC-like and total counts in the order of the v15 volume. Each trajectory has unique agent indices. Arrivals reuse external templates. This model cannot determine a return to the same organ.
