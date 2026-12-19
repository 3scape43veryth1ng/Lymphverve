# Human lymph node maintenance study

**Lymphverve was created by Hyeonjun Jeon (KAIST).**

## Result

All 12 seven-day simulations failed to maintain the initial B-rich, T-rich and GC-like regions. More HEV branches improved total retention. A finite store of residual antigen supported transient GC-like division. Neither intervention preserved the three structures for seven days. This is a failure of the tested parameterizations. A healthy resting lymph node can lack active germinal centers.

The test starts from 53,275 human lymph node metadata records, including 19,903 B and 21,302 T cells. A single human RNA reference supplies 225 measured profiles, reused for 48,232 agents. One synthetic lymph node, one separate spatial section and three stochastic seeds give computational replicates. They cannot estimate between-person uncertainty. See [input provenance](LOCAL_NODE.md) and the [assay audit](v17/assays.json).

### Seven days with open boundaries

Mean values for each condition across three seeds. [Individual seed results](v17/outcomes.csv) include the 24-hour controls.

| Condition | Agents | Volume vs start | B | T | GC-like B | Tfh-like | Divisions |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Baseline | 12,150 | 51.3% | 874 | 3,175 | 0.7 | 6.0 | 0.0 |
| Residual antigen | 12,203 | 51.4% | 856 | 3,296 | 6.0 | 6.3 | 673.7 |
| 2× HEV multiplicity | 19,674 | 61.6% | 1,836 | 7,347 | 0.7 | 11.3 | 0.0 |
| 2× HEV and residual antigen | 19,733 | 61.7% | 1,814 | 7,465 | 13.7 | 14.3 | 759.0 |

The day-seven baseline mean was 12,149.7 agents and 51.3% of initial volume. The population changed slowly by the final two days, after losing about 77% of its starting size. Bulk, B, T and GC maintenance are different tests. A stable depleted population fails the initial-state test.

| Baseline mean over seeds | Start | Day 1 | Day 3 | Day 5 | Day 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| B | 19,903 | 9,013 | 1,768 | 939 | 874 |
| T | 21,302 | 8,356 | 3,389 | 3,230 | 3,175 |
| GC-like B | 508.7 | 234.3 | 31.7 | 3.0 | 0.7 |
| Tfh-like | 2,700 | 1,212.7 | 123 | 20.3 | 6 |
| FDC program | 0.660 | 0.403 | 0.128 | 0.051 | 0.039 |
| T-zone reticular program | 0.698 | 0.397 | 0.158 | 0.116 | 0.113 |

**Blood supply and residence.** From 653,836 modeled B/T/NK blood passes, 267,526 reached the wall, 193,225 rolled and 84,243 entered. Another 3,619 DC agents entered through the afferent route. There were 125,524 exits and 3,463 losses. These are rounded seed means. A pass is an opportunity, and gives no information about individual recirculation history.

| Lineage | Mean HEV entries | Mean exits | Mean losses | Day-one entrants drained within 24 h | Mean of seed median exit ages |
| --- | ---: | ---: | ---: | ---: | ---: |
| B | 7,959 | 26,594 | 394 | 72.3% | 12.2 h |
| T | 64,442 | 82,274 | 295 | 90.9% | 7.2 h |
| NK-like | 11,842 | 16,656 | 181 | 61.6% | 16.7 h |

The lineage mix of passing blood is a strong input. The initial tissue composition reflects sampling across donors and can differ from an intact node. Only 9% of the blood supply was assigned to B cells, while B cells made up 37.4% of the initial atlas sample. Low B delivery and substantial B egress together depleted follicles. Frequent HEV arrivals also failed to compensate for short T residence. The day-one cohort includes every entrant, including lost agents, with at least six days of follow-up. Their synthetic dwell times have no direct human calibration.

**GC turnover.** Baseline losses per seed averaged 315.7 GC-like lymphatic exits, 186.7 selection losses and 5.7 other losses. No mature GC or Tfh state enters from blood. New GC or Tfh differentiation is absent. In the absence of antigen, a GC-like population can only stay constant or fall. The residual-antigen test relaxes this constraint for B cells. It produced 626, 686 and 709 daughter agents, with 6, 12 and 0 GC-like agents remaining at day seven. Neither test establishes that real GCs cannot persist. The declining Tfh pool is a structural limitation that an entry-rate change alone cannot solve.

### Sensitivity after 24 hours

| Condition | HEV entries | Agents | Volume | GC-like B | GC exits | GC selection losses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Baseline | 13,765 | 27,121 | 71.8% | 234.3 | 167.7 | 103.7 |
| Residual antigen | 13,769 | 27,274 | 71.9% | 431.0 | 228.0 | 120.3 |
| 2× HEV multiplicity | 27,571 | 34,841 | 80.9% | 236.3 | 165.7 | 105.7 |
| 2× HEV and residual antigen | 27,597 | 35,021 | 81.1% | 455.7 | 206.0 | 124.7 |
| Pooled secretion | 13,642 | 26,801 | 71.3% | 226.3 | 180.3 | 98.7 |
| S1PR2 restraint off | 13,581 | 26,649 | 71.1% | 151.3 | 259.3 | 93.7 |
| Tfh help off | 13,764 | 26,507 | 71.0% | 108.7 | 155.7 | 242.3 |
| 1,300 lymphocytes/µL | 8,077 | 24,039 | 67.9% | 226.0 | 177.0 | 100.7 |
| 3,500 lymphocytes/µL | 22,067 | 31,694 | 77.3% | 232.0 | 170.0 | 104.3 |
| Half HEV area | 7,871 | 23,827 | 67.6% | 231.7 | 171.0 | 103.3 |
| Double blood speed | 15,981 | 28,241 | 73.1% | 236.3 | 174.3 | 96.0 |
| One vessel per path | 413 | 19,869 | 62.5% | 225.7 | 174.7 | 105.0 |

With S1PR2 restraint disabled, mean GC-like exits increased from 167.7 to 259.3. With Tfh support disabled, mean selection losses rose from 103.7 to 242.3. This distinguishes two mechanisms in the equations. The Tfh intervention changes both survival and dwell. These effects cannot be read as physiological effect sizes. The subtype control changes secretion to the pooled v16 rule while retaining the new blood, lipid and local support calculations. Its 24-hour GC-like count differed from baseline by only eight agents on average. These short runs cannot establish which subtype is necessary for long-term maintenance.

### Spatial persistence and detectability

The B mask contained 10, 9 and 8 initial connected regions. The T mask contained 6, 6 and 7. The GC proxy contained 11, 6 and 12. No primary baseline component matched its starting region on day seven. There were still 2, 1 and 1 B-rich regions. Their positions and extents failed the one-to-one overlap test. Components are thresholded spatial proxies. Their number does not count histological follicles.

| Day 7 average | B Dice | T Dice | GC Dice | Matched B | Matched T | Matched GC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Baseline | 0.072 | 0.056 | 0.000 | 0.00 | 0.00 | 0.00 |
| Residual antigen | 0.080 | 0.054 | 0.000 | 0.00 | 0.00 | 0.00 |
| 2× HEV multiplicity | 0.076 | 0.093 | 0.000 | 0.00 | 0.00 | 0.00 |
| 2× HEV and residual antigen | 0.078 | 0.085 | 0.000 | 0.00 | 0.00 | 0.00 |

The 12 weekly runs failed all primary late-maintenance tests. Varying thresholds across the recorded alternatives gave mean day-seven Dice of 0.072–0.076 for B, 0.040–0.126 for T and 0.000–0.001 for GC-like regions. Across 540 snapshots the cell balance error was zero and maximum absolute tracer error was 9.66e-15.

A separate observation-only diagnostic sampled each initial map 100 times at the later counts of GC-like B, remaining B, T and other cells. Sampling uses a multivariate hypergeometric distribution without replacement, with excess agents drawn from the corresponding empirical spatial distribution when a stratum grows. The diagnostic never modifies the simulator.

| Day 1 baseline | Measured simulation Dice | Count-only mean Dice |
| --- | ---: | ---: |
| B-rich | 0.434 | 0.588 |
| T-rich | 0.172 | 0.569 |
| GC-like | 0.120 | 0.100 |

The early T-zone loss exceeds what uniform depletion alone explains. Movement, spatially selective removal and recruitment can all contribute. Both GC-like and B-rich count-only Dice reached zero on day seven. At such low counts the threshold alone can erase apparent structure. To avoid thresholding the final map, we also counted agents inside the original masks. The fraction of T cells there fell from 30.0% to 7.2%. The corresponding B fraction changed from 20.4% to 17.3%, despite the large decline in absolute B number. The original B mask occupied 11.8% of the voxels. Some residual B enrichment can coexist with loss of detectable follicle boundaries.

## Evidence and assumptions

Literature and data searches used archived articles, open project files and the supplied papers. These are targeted sources, with no systematic-review claim. We could not verify a paired estimate of total perfused HEV surface and volumetric blood flow from the same healthy human lymph node. All absolute vascular calculations below are scenarios.

| Evidence | Use and limitation |
| --- | --- |
| [CDC NHANES CBC 2015–16](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/CBC_I.htm) and [pinned data archive](https://github.com/oconnoag/NHANES_Data/tree/2d6fd5228166f0c2842146d348b9e2825f31974a/2015-2016_nhanes_raw) | Linked CBC and demographics using SEQN. Among 3,569 adults aged 20–60 with measured LBDLYMNO, the unweighted 5th, 25th, 50th, 75th and 95th percentiles were 1,300, 1,800, 2,200, 2,700 and 3,500 lymphocytes/µL. Checked against total leukocytes times lymphocyte percentage. The cohort includes people with health conditions. Use those percentiles only as scenario inputs. |
| [Mandala et al.](https://doi.org/10.1016/j.jaci.2009.10.010) · [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2887487/) | Healthy Malawian adults aged 20–60, n = 49. Median absolute count 2,000/µL. Separate median fractions for CD19 B, CD3 T and NK were 9%, 73% and 16%. The remaining 2% is unassigned. Combining these fractions with NHANES is a cross-cohort assumption. |
| [Human PNAd study](https://pubmed.ncbi.nlm.nih.gov/1712790/) and [Cruz de Casas et al.](https://doi.org/10.1038/s41577-023-00965-8) | Selectin-dependent rolling and chemokine/integrin-dependent arrest. RNA for a biosynthetic enzyme cannot measure the surface PNAd epitope. |
| [Stein et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC1887701/) and [Gong et al.](https://doi.org/10.1016/j.jtbi.2013.06.016) | Mouse peripheral lymph node venules and nonhuman primate T-region density constrain scale only. Fast leukocyte speed is distinct from bulk blood speed. The earlier [fluid study](https://doi.org/10.1089/lrb.2015.0028) concerns exchange with blood vessels more generally. Its exchange area cannot supply the HEV-specific surface. |
| [HuBMAP Human Reference Atlas lymph node table v1.4](https://doi.org/10.48539/HBM653.DWLS.438) · [source rows](https://github.com/hubmapconsortium/hra-kg/blob/7950003fff8a837f252551eb777055cfd8186e6d/digital-objects/asct-b/lymph-node/v1.4/raw/asct-b-vh-lymph-node.csv) | FDC, TRC, MRC and vascular marker choices. Some rows explicitly extrapolate from mouse. |
| [Smith et al.](https://doi.org/10.1038/s41467-025-61214-1) | Human Xenium, single-nucleus and tissue data distinguish CXCL13-positive FDCs, B-zone, T-zone and perivascular stroma. Reactive controls and Castleman disease samples provide context. We did not fit healthy kinetics to diseased tissues or claim replication on this cohort. |
| [Ansel et al.](https://doi.org/10.1038/35018581), [Jarjour et al.](https://doi.org/10.1084/jem.20132409), [Wang et al.](https://doi.org/10.1084/jem.20111449) | Animal evidence for CXCL13 and lymphotoxin feedback, MRC contribution to the FDC lineage and effects of FDC loss. This motivates local coupling without specifying follicle positions. |
| [Green et al.](https://doi.org/10.1038/ni.2047), [Moriyama et al.](https://doi.org/10.1084/jem.20131666), [Stebegg et al.](https://doi.org/10.3389/fimmu.2018.02469) | Animal and review evidence for S1PR2-mediated confinement of GC B and Tfh cells, local Tfh help, CD40L, IL-21 and selection. Only aggregate support and motility effects are represented. |
| [Bouafia et al.](https://pubmed.ncbi.nlm.nih.gov/30521495/) and the supplied [Chen et al.](https://doi.org/10.1038/s41590-026-02698-x) | Human ARHGEF1 deficiency supports the broader Gα13 pathway. Mouse confinement phenotypes can be stronger with disruption of Gα13 than S1PR2 alone. Other receptors, including human P2RY8, remain unresolved. |

### Human spatial RNA and cell state evidence

[10x Visium V1 Human Lymph Node](https://www.10xgenomics.com/datasets/human-lymph-node-1-standard-1-0-0) was reanalyzed from the original filtered count matrix archived in [two sources](v15/sources.json). Its local H5AD conversion retains 4,035 barcodes and 36,601 features. The model uses 3,991 matched barcodes. [Preparation](v17/prepare.py) normalizes each gene by library size, applies log1p of counts per 10,000, then smooths once with half-weighted immediate neighbors on the actual slide. Each nonzero gene and the panel mean are scaled to their 98th percentile with a ceiling of one. These scores describe relative marker activity in mixed capture spots. They cannot measure cell frequencies or protein concentrations.

| Initial activity | Markers |
| --- | --- |
| FDC-associated | CXCL13, CR1, CR2, MFGE8, FDCSP, VCAM1 |
| T-zone reticular | CCL19, CCL21, IL7, PDPN |
| Marginal reticular | TNFSF11, MADCAM1, ENPP2 |
| CXCL12-rich stroma | CXCL12, CXCL14, DCN |
| Perivascular / matrix | CD34, PI16, COL15A1, PDGFRA |
| LT and TNF response | LTBR, TNFRSF1A, TNFRSF1B |
| Adhesive endothelium | ICAM1, VCAM1, CD34, CHST4 |
| Confinement | S1PR2, GNA13, ARHGEF1 |
| Helper potential | ICOS, CD40LG, IL21 |
| S1P clearance potential | SGPL1, PLPP3 |

On the same slide, Spearman correlation with [cell2location-derived](v14/sources.json) abundance was 0.840 for the FDC panel and 0.255 for helper potential versus GC Tfh. Against [368 positive manual GC labels](https://github.com/osmanbeyoglulab/STAN/blob/4925a004df1336158b83580dc05ddc02a69b8b8d/resources/lymphnode_annotation/manual_GC_annot.csv), AUROC was 0.901 for the FDC panel, 0.918 for confinement and 0.570 for helper potential. These are internal checks with potentially overlapping features. Neither manual labels nor later spatial measurements feed the equations. One section cannot recover a unique 3D organ or validate seven-day behavior.

The [Kleshchevnikov et al.](https://doi.org/10.1038/s41587-021-01139-4) reference subset contains one GC B profile, 11 Tfh profiles and one GC Tfh profile. Of the 225 LN cells, four have nonzero S1PR2, 21 have CD40LG and none have IL21. The single GC B profile has no S1PR2 reads. Across the 3,991 Visium spots, detections are 1,767, 1,117 and 182 respectively. A spot can mix multiple sources. The human evidence does not identify the strength of receptor activity or the duration of help. The model retains basal responses and uses the spatial scores as initial conditions. No transcript was imputed as an observed count.

## Dynamics

The [maintenance engine](v17/maintenance.js) extends the existing [3D geometry, transport and mechanical feedback](LOCAL_NODE.md) and the [staged sinus exchange model](TRAFFIC.md). A one-minute integrator tracks live agents, including transient probes and returns. Every five minutes, current occupancy and strain update secretion, lipid balance, vessel support and capsule loading. The original tissue section initializes the model by a one-to-one spatial rank projection. B, T and GC masks are never queried by the movement, secretion or exchange rules. The structural scaffold and vessel topology remain. Initial molecular fields can persist through their finite turnover.

### Blood delivery

For N displayed HEV centerlines of total length L mm, let M be effective vessels per path, r the lumen radius in mm, u speed in mm/s, a the available area multiplier, s the cube root of relative volume and f the load-dependent perfusion factor.

```text
A = 2 π r L M s a                         mm²
Q = 60 N M π r² u f                       µL/min
w = assumed initial cell density × V₀ / initial agent count
E[passes per minute in group j] = supply × C × Q × blood fraction[j] / w
P(wall encounter | pass) = 1 − exp(−k A / Q) for Q > 0
```

- C defaults to 2,200 lymphocytes/µL. N = 20, L = 8.829 mm, r = 0.020 mm, u = 1 mm/s, M = 32, k = 1 mm/min and initial density = 1 million cell equivalents/mm³. V₀ is 3,991 cubes of side 0.292 mm. The resulting w is about 1,865 cell equivalents per agent and remains constant. The larger radius in the renderer improves visibility.
- The baseline starts at A = 35.50 mm², Q = 48.25 µL/min and P = 0.521. That implies roughly 106,160 total lymphocyte passages per minute before lineage assignment, sampling or wall contact. The selected lineages produce about 55.8 simulated passes per minute initially. The physical scale is hypothetical. Multiplicity, velocity, capture and packing are confounded. The calculation treats effective vessels as parallel paths and does not solve a vascular pressure network.
- Poisson passes are thinned first by wall contact, then by SELL/PNAd rolling and CCR7-dependent arrest with integrin and adhesion terms. Local vessel availability, DCs and CCL21 influence entry sites. At fixed area, increasing flow transports more cells but reduces contact probability per pass. Blood concentration, area or flow of zero gives zero HEV entry. Afferent DC entry remains separate. Lymph flow has its own control.
- The model samples eligible lineage records with replacement from the original cohort, excluding mature GC and Tfh proxies. This is an external statistical reservoir. It cannot distinguish first visits from returning lymphocytes. No rate uses a deficit from a target count.

### Stromal support, GC confinement and growth

The five stromal programs overlap. They represent activities, with no claim of reconstructing individual fibroblast lineages. Each activity approaches a local stimulus by an exponential update. LTB and TNF expression proxies, current lineage occupancy and strain regulate support. FDC activity uses local B occupancy, prior FDC activity and marginal reticular contribution. TRC activity uses current T occupancy and DC support. Matrix-rich and perivascular programs respond to matrix strain, local occupancy or vascular structure. The corresponding relaxation times for FDC, TRC, MRC, CXCL12-rich and perivascular programs are 960, 900, 1,440, 1,440 and 1,800 minutes. These are hypotheses. Their outputs supply CXCL13, CCL19/21, CXCL12, BAFF, IL-7 and adhesion. Existing tissue diffusion and advection carry soluble fields. No fixed B or T zone supplies fresh chemokine.

S1PR1 participates in crossing the sinus wall. A separate saturating S1PR2-like response reduces GC B and Tfh motility and probing, with a bias against increasing simulated interstitial S1P. It never directly switches S1PR1 off. A steady two-compartment S1P model responds to lymph flow and local clearance. Local help H combines current Tfh density, helper program and FDC support. It affects dwell and the GC selection loss hazard of 0.00065/(1 + 10 H) per minute in the tissue-search state. Neither chemokine gradients nor contact probabilities are calibrated human measurements.

Baseline has no external stimulation or antigen store. In the residual condition, an initial store D proportional to FDC activity decays with a 48-hour intrinsic half-life plus local consumption. After six hours of agent age, the additional daughter production hazard is 0.003 H D/(0.12 + D) per minute. A daughter inherits the parent's location and reference state. This birth process has no explicit parent cell cycle, somatic hypermutation, affinity measurement, cognate antigen specificity or dark/light-zone recycling. It is a sensitivity test of local support. The combined condition was added after the separate runs as an exploratory interaction check. With both interventions the mean GC-like population was 456 after one day and 13.7 after seven days. The final GC-like Dice was zero for every seed.

Population accounting is exact at every saved time point. Initial count plus HEV entries, afferent entries and births minus drains and losses equals current count. The volume follows a compliant bulk stress law with an initial reference configuration, without a lower bound or a population correction. An important remaining simplification is limited turnover. Among initial agents, plasma, myeloid, stromal, endothelial, other and original DC groups total 5,209 and lack turnover in these runs. Their contribution is substantial after lymphocyte depletion. Recruited DCs have finite survival. A positive final count and volume are insufficient evidence of homeostasis.

## Test design and reproduction

The [study runner](v17/study.js) uses seeds 301–303. All conditions within a seed start with identical B, T, GC and total voxel counts. The runs use the same seed for each comparison. Random histories can diverge after an event changes agent ordering. Four conditions run for 10,080 steps each. Eight additional conditions run for 1,440 steps each. An inert tracer is released only to verify transport balance. Checks include total and lineage mass, event-stage accounting, positive finite volume and tracer error below 10⁻⁸. All clocks in the saved series are in minutes.

The [read-only analysis](v17/analysis.py) reuses the [v16 criteria](v16/analyze.py). Bulk maintenance requires count and volume within ±10% of initial levels at each six-hour observation from day five to day seven, and absolute fitted drift at most 2% of the initial value per day. For each voxel, include its agents plus half those in each face neighbor. At least 12 weighted agents are required. B and T masks each require 55% of total agents. GC-like masks require two weighted GC-like B agents. Components have at least six face-connected voxels. One-to-one matching maximizes summed intersection over union, accepting pairs at 0.25 or higher. Both overall Dice overlap and matched fraction must reach 0.5 at every late observation. Alternative 50% and 60% thresholds, and GC thresholds of 1.5 and 2.5, accompany the primary analysis. These benchmarks describe preservation of initial material coordinates. They may penalize biologically meaningful reorganization.

From the repository root with Node.js 22.12+ and a Python 3.11+ virtual environment, run the following commands. Raw RNA requires the data sources listed in [the input guide](LOCAL_NODE.md). The shipped relative fields allow a metadata-only build without those files.

```sh
npm ci
npm test
npm run build
python -m pip install -r v15/requirements.txt
python v15/prepare.py --fetch
python v17/prepare.py
npm run build:research
python v17/reproduce.py --jobs 3
```

The optional same-slide manual check uses a hash-verified `.cache/v14/gc.csv` from [the manifest](v14/sources.json). Rebuilding the blood summary uses the pinned NHANES mirror. Only derived fields and aggregate results are shared with the source. A single run is available with `node v17/study.js 301 full 10080`. To rescore the archived results, run `python v17/analysis.py` then `python v17/report.py`. The resulting `v17/results/Lymphverve-maintenance.html` is self-contained. The data tables include per-minute timestamps for snapshots, event totals, cohort follow-up, stromal means, all threshold variants and density controls.

In the research build, open **3D node → Anatomy → Blood, stroma & GC**. The default scenario uses released priors. Use the color menu for the stromal programs and choose **Export tissue programs** to inspect every voxel. The portal CSV includes modeled blood passes and the effective HEV parameters. Vessel count and checkbox changes restart the simulation. Sliders intervene at the current time. Start a fresh run to reproduce a constant condition. The public metadata-only cohort lacks direct GC identities. Use the research payload for these experiments. Respect the original data terms and retain the creator credit.
