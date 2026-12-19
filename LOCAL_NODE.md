# Human lymph node, version 15

This is the historical baseline. See [the current traffic study](TRAFFIC.md) for changes to entry, exit, the default cohort, sinus architecture and the seven-day analysis.

**Lymphverve was created by Hyeonjun Jeon (KAIST).**

## Research principle

Begin with an anatomically structured organ. Initialize cell states, B and T enrichment, available GC and Tfh signatures, and stromal and chemical states from evidence. Record what was observed, inferred and assumed separately. Release spatial instructions after initialization. Let the tissue retain physical structure and molecular memory. The experiment asks whether that structure persists, reorganizes or disappears through reciprocal coupling of cells, chemistry, mechanics and flow. A failure to maintain organization is a result to report.

Future changes should preserve the distinction between an initial condition, a material property, a boundary condition and a measurement used only for evaluation. Keep a mixed-start control. Do not restore a target cell count, ratio, compartment position, follicle count or volume after a step. Compare predictions to independent tissues and longitudinal perturbations before treating an effect as a biological discovery. See [the release test](tests/volume.test.js) and [the feedback implementation](v15/feedback.js).

## Using the workspace

- **3D node** opens on a whole, deformable model. Rotate by dragging, pan with Shift and drag, and zoom with the wheel. Click a bright cell. **Cutaway** removes material in front of a view-aligned plane for inspection only. **Download 3D model** saves an unclipped GLB snapshot in meters. The geometry CSV uses µm. Surface widths, cell glyphs and the filament thickness are illustrative. The faint texture depicts local composition. Only the brighter agents count as cells.
- **Cell atlas** switches between an explicitly prepared RNA study, a large Tabula Sapiens cohort and a local import. The RNA build starts with 225 measured profiles. Select Tabula for the denser experiment. Agent IDs are unique within a run. A record ID identifies a source template and can be reused at entry. A donor or clone field belongs to the template. It cannot identify a newly recruited cell.
- **Anatomy → Tissue** starts in **Release priors**. **Rigid capsule** keeps secretion feedback at fixed volume. **Fixed sources** runs the original spatial reference control with anchored production baselines, local modulation, no bulk expansion and no GC-specific refinement of broad Tabula labels. **Section model** uses the earlier projected geometry and anchored sources. Changing these settings restarts the run. A matched rigid control isolates bulk compliance better than comparing different geometries.
- **Spatial agreement** shows the initial and current Pearson correlations of modeled local fractions with the 10x reference. Empty voxels contribute zero fraction. The B readout includes plasma cells. T includes regulatory cells. GC-like counts use a GC annotation or a borrowed profile with this state. The display and exported tissue history are read-only. The color menu can show B, T or GC-like fractions. These metrics cannot prove follicle integrity or GC function.
- **RNA trajectories** shows B, CD4 and CD8 expression neighbors. Select a gene for the vertical axis and a point to identify its linked agent. **Find gene** queries the full measured feature list in the study build. Zero is distinct from missing. Counts, normalized measurements, pseudotime and model interpolation are labeled separately. Cell maps and selected tracks include the queried gene. Tracking stops at exit or loss.
- **Visium section** always shows the original section coordinates. Select **Spot RNA · 10x** for the 144-gene spot panel. Section exports include integer counts and full library sizes in the study build. Whole-node density, tracer and strain on this tab are projections through a computational correspondence. A physical cut through the 3D simulation and this tissue section are distinct observations.
- **Local exchange** controls supply, egress and a DC stimulus. The event ledger records each entry, lymphatic exit and loss separately. **Open system** off suspends all three. **FRC scaffold** independently controls visibility and remodeling. **Fluid flux** draws a subset of signed mean fluxes. No whole-body return routing is used.

## What was actually acquired

[Source manifest](v15/sources.json) pins immutable URLs, file sizes and SHA-256 digests. The original CELLxGENE Tabula H5AD was unavailable in this build environment. The CELLxGENE links in [the importer](v14/import_human.py) are acquisition options. No barcode match between the single-cell studies or between cells and spots is assumed.

| Material | Scope | Operation |
|---|---|---|
| [Kleshchevnikov et al.](https://doi.org/10.1038/s41587-021-01139-4), [archived test subset](https://github.com/christopher2026/Spatial-Immunology-Atlas-Pipeline/tree/29bcbb097c62dfbb4387d03045df58f826b28a09/assets/test_data) | Public stratified sample of 500 real dissociated lymphoid profiles | Keep human mLN, tLN and iLN, excluding flagged doublets. Retain 225 records, 31 detailed labels, 6 donors and all 10,237 supplied symbols. The 931,448 counts cover the supplied matrix only. |
| Tabula Sapiens v1, [Biohub](https://github.com/czbiohub-sf/tabula-sapiens) | 53,275 LN metadata rows from three donors | In the study build 48,232 initially receive an independently sampled compatible RNA proxy, 34,170 with a coordinate. A broad label permits a lineage proxy. Unsupported matches remain missing. The clean source build omits the per-cell RNA files. |
| [10x V1 Human Lymph Node](https://www.10xgenomics.com/datasets/human-lymph-node-1-standard-1-0-0) | 4,035 filtered tissue barcodes × 36,601 features, 83,676,723 counts | Two study archives, [spatialflow](https://github.com/rezwan-lab/spatialflow) and [CellNEST](https://github.com/Li-Wentao/CellNEST), contained identical filtered feature-barcode H5 bytes. This verifies the copies against each other. Direct vendor verification remains outstanding. Coordinates and 3,991 shared barcodes matched the existing section to within 0.0051 µm after an affine pixel fit. |
| [Cirrocumulus](https://github.com/lilab-bcb/cirrocumulus) processed V1 spatial H5AD | 3,962 × 18,467, 3,956 overlapping barcodes | Its median library ratio to the filtered H5 was 0.839, Spearman rho 0.998. No shared library total was equal. Only the H5 supplies count data. |
| A1 and D1 spatial H5AD archives | 3,484 and 3,359 observations | CD79A/MS4A1 rank correlations 0.189 and 0.091. CD3D/CD3E correlations 0.173 and 0.115. Only unambiguous symbols were used. These weak checks do not validate dynamics. |

A Visium capture spot contains a mixture. GC-associated AICDA, BCL6 and RGS13 averaged after log normalization gave AUROC 0.947 versus 0.787 for MS4A1, CD79A and CD19 against 368 manually annotated positives among 3,991 spots on this same section. Manual GC labels are excluded from solver inputs. All 4,035 libraries remain available in the derived count H5AD. The supplied H5 is already filtered by the original pipeline.

## Cellular state evidence

The RNA sample retains 110 mLN, 74 tLN and 41 iLN cells. The two represented study codes are James_2020 and Park_2020. Stratified sampling distorts type frequencies. Age, site, study and donor effects are confounded. Only one measured B cell is labeled B_GC_IZ. A quiescent node can lack active germinal centers. None should be inferred simply from the presence of a follicle.

The measured expression value is log1p(10,000 × count / source n_counts). The full source denominator can exceed the sum of the supplied gene panel. A 140-gene panel supplies scores to the simulation. [Preparation](v15/prepare.py) constructs symmetric five-neighbor graphs on lineage-specific standardized RNA features and requires at least two detected markers per cell, ten records and five naive roots. The score is the mean shortest-path distance to the naive roots, scaled from the minimum to the 99th percentile and clipped to [0,1]. No XY position enters those distances. The graphs have 341 undirected edges.

| Lineage | Coordinates | Naive roots | Features | Median leave-one-root SD |
|---|---:|---:|---:|---:|
| B | 30 | 8 | 23 | 0.0375 |
| CD4 | 31 | 9 | 26 | 0.0401 |
| CD8 | 32 | 12 | 26 | 0.0170 |

The other 132 profiles have missing pseudotime. The rooted axis is relative within each lineage. Distances cannot establish direction, elapsed time or clonal ancestry. Fifteen of 18 donor-omission refits retained support, with median Spearman rho 0.988 on shared records. Excluding D6 removes 148 cells and leaves only 4, 2 and 2 roots, respectively. All three fits fail the minimum in that case. This sensitivity check does not demonstrate generalization to an unseen donor. Browser filters subset an existing graph without refitting it.

Every ten minutes a modeled state moves partway toward a same-lineage neighbor selected by local composition and measured receptor profiles. B cells respond to a helper-like input and CXCL13, T cells to accumulated DC contact. Gene interpolation follows the selected edge and adjusts chemotactic sensitivity. An observed RNA vector is immutable. Generic imports use the [v14 diffusion coordinate](HUMAN.md) and when available adjacent ranks within a lineage. This is a hypothesis about reversible state changes. It has no validated antigen recognition, division, affinity maturation, complete differentiation program or human kinome kinetics.

## Structure, flow and reciprocal feedback

The initial human-scale geometry is a hypothesis with a long axis of 8.64 mm. A single section cannot recover vascular branching, organ depth or a unique tissue registration. [The volume generator](v15/organ.py) constructs a continuous indented capsule, four afferents, a subcapsular shell, sinus branches, one efferent, an arterial and venous tree and 20 HEV segments. It pairs equal-sized bins of ranked XY coordinates recursively between a 292 µm cubic lattice and the reference section. The 3,991 voxels and 11,014 face links span X, Y and Z. Depth and the correspondence are synthetic. The surface used for collision checks is shared with the renderer. The subcapsular and perivascular structures are coarse exchange neighborhoods. Individual vessel lumens are unresolved.

A spatial start draws cell locations from type abundance. For the large RNA-supported experiment, broad labels linked to a GC-like or Tfh-like proxy can refine their initial locations. The mixed control randomizes position while retaining initial anatomical and chemical heterogeneity. The 3D release mode subsequently derives local B, T, helper, DC and lymphotoxin inputs from current occupants. It updates stored production states, collagen, sources and link properties at five-minute intervals. There is no repeated B, T or GC target draw. HEV availability, lymphatic access, vessel topology and the initial structural network remain material or boundary properties. The molecular fields retain finite memory. The test suite erases all spatial source arrays and target labels after initialization and checks identical dynamics.

[Hydraulics](v15/hydraulics.py) solves a mixed graph problem. With oriented incidence D, resistance R, mass M, exchange G and reservoir input b, the equations are

    (R + i ω M) q − Dᵀ p = 0
    D q + G p = b

The projected viscous coupling acts on neighboring edges. Wall friction applies everywhere. A matrix-dependent porous resistance is added outside the sinus-like domain. Blood exchange has sign proportional to p − p_blood + σ Δπ. The mean solution and one harmonic with 2 s period and 30% relative amplitude are cached. Positive and negative half-wave fluxes are integrated analytically for upwind transport. At reference size the volume graph has 45 inlet voxels, 1,879 low-drag links and 142 sites with net flow from blood to tissue. The numerical mass residual is below 10⁻¹². The blood fraction is highly parameter-dependent. This reduced graph is not a body-fitted Navier–Stokes solution.

Each minute comprises two 30 s solute steps with automatic subdivision if necessary, persistent biased 3D motion, occupancy penalties and contact and traffic updates. The nominal diffusion coefficient is 12 µm²/s. Densities and gradients scale with organ size. The inertia and drag coefficients, viscosity scaling, rates, marker weights and effective DC interaction distances are illustrative. No individual protein dynamics, direct measurement of shear, absolute concentration, receptor occupancy or atomistic MD is claimed.

The default bulk response is a dimensionless Kelvin–Voigt approximation. Writing u = log(V/V₀), l = log((1 + N)/(1 + N₀)) and a = mean contact signal with a small denominator regularizer, the five-minute increment is

    Δu = (5/110) [0.72(l − u) + 0.4a − κu − 0.6u³]

κ depends on mean FRC link weight and strain. Linear dimensions scale by exp(u/3). Expansion dilutes existing concentrations, changes lengths, effective perfusion, diffusion, migration in material coordinates and contact reach. The passive tracer stores mass. Stromal links can stretch, relax, retire and re-form. There is no hard volume floor. The bulk approximation scales a fixed branch topology and reuses reference pressures. There is no explicit lymphangiogenesis, anisotropic capsule remodeling or regional re-solution of the fluid momentum equations after deformation.

## Evidence used to select mechanisms

| Source | Mechanism retained | Boundary of interpretation |
|---|---|---|
| Giantesio, Girelli and Musesti, *A model of the pulsatile fluid flow in the lymph node*, supplied manuscript, equations 1–2 | Distinct free and porous regions and pulsatile pressure | One periodic component, no patient-specific waveform |
| [Giantesio et al., 2022](https://doi.org/10.1007/s11538-022-01103-6), equations 1–2 | Reduced Stokes and Darcy–Brinkman resistance and harmonic decomposition | The mesh need not be spherical |
| [Jafarnejad et al., 2015](https://doi.org/10.1089/lrb.2015.0028), equation 3 | Reversible hydrostatic and oncotic exchange with blood | No transfer of mouse absolute flow rates |
| [Gong et al., 2013](https://doi.org/10.1016/j.jtbi.2013.06.016), sections 2.4.1–3 | Separate HEV, afferent DC entry, persistent movement and lymphatic egress | No periodic wrap or simulated systemic identities |
| [Vancells et al., 2026](https://doi.org/10.3389/fimmu.2026.1843390), sections 2.4.1–4 | Stromal access, finite competing DC contacts and decaying signal | Two effective slots, 45 µm capture and 55 µm release thresholds are hypotheses |
| [Assen et al., 2022](https://doi.org/10.1038/s41590-022-01257-4) and [Mechanics drive lymph node expansion](https://doi.org/10.1038/s41590-022-01277-0) | Load, strain sensing, adaptation of the reticular network and capsular resistance | Phenomenological mechanics, no fitted material constants |
| [Girard et al., 2012](https://doi.org/10.1038/nri3298), [Bajénoff et al., 2006](https://doi.org/10.1016/j.immuni.2006.10.011), [Matloubian et al., 2004](https://doi.org/10.1038/nature02284), [Shiow et al., 2006](https://doi.org/10.1038/nature04606) | HEV homing, stromal access and competing S1PR1 and CD69 inputs | RNA scores are indirect, sparse evidence |
| [Stebegg et al., 2018](https://doi.org/10.3389/fimmu.2018.02469) and [Cruz de Casas et al., 2024](https://doi.org/10.1038/s41577-023-00965-8) | GC support, B–stromal interactions and site heterogeneity | Neither GC selection nor tissue of origin is identified by these data |

## Exchange hypotheses

Availability of templates comes from the selected sample. CCR7, SELL and ITGAL inform homing. ACKR1, CHST4, ICAM1 and PECAM1 inform candidate vascular sites. CCL21 and local DC abundance modify opportunities for arrest. The early-like score includes TCL1A, TCF7, LEF1, IGHD, NT5E and CD24. CD38, CD83, CD69, ICOS, CD86 and HLA-DRA inform an activated-like score. These overlapping panels are heuristic. RNA dropout and sorting affect them. Lymphatic proximity and LYVE1, PDPN and PROX1 affect exit opportunity. S1PR1 and KLF2 compete with contact retention and CD69-like signals. BAFF and IL-7 affect the small loss hazard. Only lymphoid groups other than plasma cells currently have loss and exit hazards. DC accumulation therefore limits long-horizon interpretation.

The external opportunity scale uses eligible starting records. The five Poisson intensities per opportunity per minute are 0.00093 circulating-like, 0.000027 early T-like, 0.000042 early B-like, 0.00004 + 0.00016 × stimulus activated-like, and 0.000008 + 0.000025 × stimulus for afferent DCs. HEV routes also use a local support multiplier. No arrival is generated for an absent pool. A label cannot identify a same-node return, a newly produced thymic or marrow emigrant, or previous antigen encounter. Independent blood, lymph, paired clonotypes, lineage or recent-emigrant evidence and residence times are needed to estimate these fluxes. A 225-cell enriched panel supplies no natural abundance or turnover rate.

## Six-hour checks

Three seeds, 301–303, were used for every condition. The primary 3D release experiment has seven conditions and 21 runs. A further 33 whole-volume and 33 section runs retain anchored source profiles as controls. The table shows three-seed means at six hours. The large cohort begins at 53,275 agents. Volumes are relative to the initial size.

| 3D release run | Resident | Entry | Exit | Loss | Volume | B fraction r | T fraction r | GC-like r |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Open | 66,722 | 17,555 | 3,999 | 108 | 1.102 | .524 | .569 | .221 |
| Rigid capsule | 66,909 | 17,720 | 3,974 | 112 | 1.000 | .513 | .563 | .208 |
| Mixed start | 66,569 | 17,539 | 4,131 | 115 | 1.100 | .347 | .355 | .034 |
| Closed | 53,275 | 0 | 0 | 0 | 1.000 | .559 | .609 | .225 |
| DC cue | 69,700 | 20,640 | 4,095 | 120 | 1.124 | .502 | .544 | .215 |
| Supply × 0.2 | 53,069 | 3,492 | 3,597 | 100 | .999 | .543 | .593 | .233 |
| Measured sample, starts at 225 | 257 | 44 | 11 | 0.7 | 1.064 | .022 | .028 | .020 |

The released open cohort starts at B r = .719, T r = .756 and GC-like r = .435. By six hours all have declined. The mixed case retains initial molecular heterogeneity and cannot prove spontaneous follicle formation. There were zero effective DC contacts in the measured-only runs at this sparse density. The larger experiment reuses templates and cannot provide independent samples of gene expression. Counts close exactly in every run. Tracer mass plus cumulative removal differs from the initial pulse by less than 10⁻¹².

The anchored whole-node control averages 4,010 exits against 14,283 in the section control. The grids, travel distances, boundary geometry and access kernels change together. This comparison flags a serious sensitivity to accessible drainage. It does not isolate a biological cause. At default supply the released organ gains 25.2% in cell count and 10.2% in volume. Lowering input can bring the endpoint near the initial count without validating homeostasis. No rate was fitted to force balance. Stable multiple follicles, lasting GC function and long-term equilibrium remain unverified.

## Reproduce locally

Use Node.js 22.12 or newer and Python 3.11 or newer. Run from the repository root in a Python virtual environment. All study matrices and experiment outputs remain outside tracked source files.

```sh
npm ci
python -m pip install -r v15/requirements.txt
python v15/prepare.py --fetch
node v15/make-maps.js
python v15/organ.py
npm run build:research
npm test
python v15/test_hydraulics.py
python v14/test_import.py
npm run audit:free
npm run audit:volume
npm run audit:local
```

The clean build uses checked-in derived maps. For the extra QC comparisons, fetch the pinned manual labels with `python -c "from pathlib import Path; import sys; sys.path.insert(0,'v14'); from common import source; source(Path('private/v15/raw'),'gc.csv',True)"` then run `python v15/prepare.py --fetch --extra --manual private/v15/raw/gc.csv`. The optional A1 and D1 inputs have repeated feature names. The four comparison symbols are checked for uniqueness.

Open **Lymphverve-Human-RNA.html** locally. The clinical status of the reference tissue is not established by the filename. To import independent CELLxGENE RNA, use **Human-import.cmd** or **Human-import.command**, or run `python v14/import_human.py --collection tabula --out private/human/ln.json` and choose **Load human cells**. See [import requirements](HUMAN.md). Keep source provenance and dataset terms with all derived outputs. Human AlphaFold kinome integration remains future work.
