# Lymphverve research guide

Lymphverve was created by Hyeonjun Jeon (KAIST).

The supported release studies the adult mouse lymph node. It includes a browser experiment, a headless simulation and an observer that cannot write back to the dynamics. Numerical experiments check hypotheses within a reduced model. Independent animal measurements are still required.

The 3D viewer starts with a one-time anatomical template and the [open homeostasis model](HOMEOSTASIS.md). See the [multi-day model](RECIRCULATION.md) for recirculation, developmental input, survival and proliferation. The historical commands below use the legacy cell boundary when no input file specifies `"homeostasis": true`. To use the open model in a batch, supply `v11/resting.json` or include that flag inside your input file's `cfg` object.

## Run an experiment

Use the installation steps in [README.md](README.md). The stock build includes three reference tables and 136 mouse structures. A reference library, model fit, recorded trajectories and MD summaries can be generated separately. Changes to embedded files take effect after rebuilding the HTML.

| Command | Result |
| --- | --- |
| `npm run build` | Offline English application |
| `npm test` | Numerical, biological logic and software checks |
| `npm run research:network` | Controlled virtual LEC responses in `v10/results/assays.json` |
| `npm run compare:network` | Ten paired 600-second simulations in `v10/results/conditions.json` |
| `node v10/experiment.js 301 302 303 10 v10/local baseline` | Ten minutes of simulated time with FRC 301, placement 302 and motion 303 |
| `node v10/experiment.js 301 302 303 10 private/pilot explore v10/examples/pilot.json` | Exploratory run using a custom reaction |
| `npm run test:network` | Tests of the current coupling, inputs, controls and observation |

### Python setup

Use a Python 3.12 virtual environment from the repository root. The browser and the Node experiment do not import Python. On macOS or Linux run the following commands.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r v10/requirements.txt
```

For Windows PowerShell use the following commands. If script activation is unavailable, run the remaining Python commands with `.\.venv\Scripts\python.exe`.

```powershell
$env:PYTHONUTF8 = "1"
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r v10/requirements.txt
```

### Crossed seed study

```sh
python v10/sweep.py --folder v10/local
python v10/analyze.py v10/local v10/results
node v10/diagnose.js v10/local v10/results
python v10/report.py v10/results
npm run build
```

- F chooses the initial stromal positions and graph. P chooses nonstromal locations and their type-specific HEV entry histories. M chooses initial polarity and motion randomness. The two placement banks reserve the union of stromal sites. A conflicting cell moves to the nearest vacant candidate. Type counts, UIDs and radii stay matched. The crossed design differs from changing a single global seed.
- The default crosses two F and P banks with three M values. The 12 runs each last six simulated hours. Each run saves 37 observations and seven sets of hourly cell coordinates. Filenames use the order F-P-M. Choose a new folder for a different experiment to avoid overwriting prior results.
- The scheduler limits concurrent CPU workers by estimated free memory and CPU count, including Linux cgroup limits. It reports visible NVIDIA devices. Use `--jobs 1` on a small laptop. The tissue solver runs on CPU and does not change the mesh or time step to meet a speed target.
- `analyze.py` checks factor hashes, common settings and input fingerprints, expected times, solver residuals, cell balance, starting FDC state, and activation scores in sampled unstimulated cells. It saves time courses, endpoints, paired effects, section summaries, HDF5 positions, two JSON tables for the UI and a credit file. Effects use 302 minus 301 with other factors fixed. M303 provides a third motion replicate. `--partial` is for inspecting available runs, and cannot establish completion.
- `diagnose.js` rebuilds the original graph, verifies its hash, and reports graph statistics in `frc.csv`. It reads the rounded hourly coordinates back in the material frame and cross-checks the online count and giant flag. The `online_match` column in `topology.csv` identifies exact agreements. A mismatch near a threshold warrants checking precision before interpretation.
- The replay compares tissue probes, whole support, face-only neighbors and a half-pitch shift of 6 µm along each axis. `external_bridge=1` means the two largest separate tissue components at 70% belong to the same component on whole support. Blank means there were too few tissue components. The saddle is the largest possible minimum B fraction along paths between the same two 75% tissue cores. A saddle above 70% connects those cores under the corresponding mask. Changing support changes the observer, with no change to cell trajectories.

The additional composition check in `topology.csv` holds the local-to-global B/T odds ratio constant. It replaces the 70% threshold by the probability corresponding to odds of `(7/3) × (B/T at observation)/(B/T initially)`. The adjusted columns describe hourly components and giant flags only. They do not recalculate persistence. This checks the detector’s response to a changing global mixture, leaving the physical effects of changing cell counts intact. Inspect `N`, `entered`, `exited`, `B`, `T` and `volume` in `timecourses.csv` before interpreting an unstimulated run as homeostasis. The mechanical scale cannot shrink below 99% of its starting length.

The report generator requires complete time courses, endpoints, graph diagnostics and paired effects. It writes `v10/results/report.html`. Change the live threshold and probe support in the first table. Later tables retain their specified settings. If present, matching optional files named `conditions.json`, `assays.json`, `omics.json` and `molecular.json` in the same folder supply separate contextual checks. After installing Playwright, run `python tests/network_report.py` to verify all six display combinations and print a PDF.

### What counts as persistence

The 252 µm material frame uses probes at 12 µm pitch, a 32 µm neighborhood and a minimum of 50 B cells. Probe neighbors within 18 µm form components at B fractions of 65%, 70% or 75%. At least 14 qualifying probes make a large component. A region must also pass radius and shape filters, have at least 100 cells inside and 100 in a surrounding shell, and exceed the shell B fraction by at least 12 percentage points. An FDC-like stromal score of at least 0.5 is required in each member of a pair.

Two nonoverlapping regions must remain separately trackable, with no giant component. A giant covers at least 80% of positive probes with at least 28 positive probes overall. Continuity requires an unambiguous match, intersection over union of at least 0.4 and centroid displacement at most 32 µm. The primary readout is the **ending streak at 70% on tissue support**. Two hours means 13 consecutive observations at ten-minute intervals. Earlier success, the maximum streak, counts, and the whole-support result are separate outcomes. A graph connection or an interrupted track alone cannot demonstrate physical fusion or death of an anatomical follicle.

The 2D map is a different observation. Paired maps use a central 24 µm slab and 9 µm hexagon pitch. The independent statistics in `sections.csv` use an 8 µm slab. Point colors show composition and brightness reflects occupancy. Observed Visium mixtures are RNA weights. Do not interpret them as exact cell counts or align the displayed maps by eye.

## Four interacting layers

### 1. Anatomy, placement and spatial priors

The generated mouse geometry retains capsule, subcapsular and medullary sinuses, lymphatic ports, blood vessels and HEVs. An exclusion-aware lattice supplies initial candidates. Cells then move continuously. The baseline density is estimated from section counts divided by an assumed effective thickness. It is an approximation to three-dimensional packing. Stromal nodes are connected by a spanning tree and additional short links. Spring lengths, displacements, tension and cellular states evolve. The links do not regenerate a measured vascular or stromal topology.

The 252 µm organ is a scaled model. The 1 mm setting uses representative particles and disables single-cell follicle tracking. Neither reproduces an individual whole node at cellular resolution. The optional LTi/LTo history changes LTβR sensitivity through proximity to vessels and graph relaxation. Its steps have no embryonic age calibration. See [Bénézech et al. on organizer maturation](https://pubmed.ncbi.nlm.nih.gov/?term=Benezech+ontogeny+stromal+organizer+cells+lymph+node) and [Jarjour et al. on FDC fate mapping](https://doi.org/10.1084/jem.20132409).

**Anatomy at time zero** initializes a cortical template and discards its spatial scores before dynamics begin. **Mixed · emergence** excludes spatial covariates. It retains fixed anatomical boundaries, nonspatial RNA priors, type-specific migration and stromal interactions. **Population** projects 369 PBS Visium spots from GSE173778 onto the material midplane by principal axes. Only Cxcl13, Ccl19 and Ccl21a emission weights enter this projection. A 2D section cannot reveal the tissue depth or supply a true individual twin. **Individual** requires already registered coordinates, animal, site and registration provenance. The implementation trusts the supplied transform. A conditioned simulation must be evaluated on held-out data.

### 2. Mechanics and transport

The steady staggered Stokes–Brinkman solve couples pressure, viscous shear and porous drag with vascular absorption and lymphatic boundary fluxes. The intended low-Reynolds-number balance is `−∇p + μ∇²u − μK⁻¹u = 0`, with divergence set by source and sink terms. This is a quasi-steady porous medium. Inertial transient Navier–Stokes and full vessel-wall mechanics are outside its scope.

Each mobile field uses conservative face transport, advection, diffusion, secretion, decay and receptor uptake. Selected species have reversible matrix binding, precursor conversion, inlet flux or exchange with a perfused reservoir. Competing receptor channels share surface availability. Autocrine and paracrine exposure arise through the same local field. Source types can be inspected, but individual secreted molecules are not source-tagged. Blood exchange is a reduced endocrine boundary condition. Changes in LEC density, diameter and permeability alter relative conductance. BEC barrier state affects blood exchange. Endothelial voxels represent patches. No new vascular branches are generated.

Cell motion combines persistent active motility, stochastic increments, flow, molecular gradients, contact adhesion and repulsion, and fiber guidance. The grid uses transport substeps to limit explicit instability. Pressure drop is in mPa, viscosity in mPa·s, permeability in µm² and diffusion in µm²/s. Ligand and receptor values use relative units. A small flow balance residual only checks numerical conservation. Molecular noise is represented through effective diffusion and stochastic tracers, with no atomistic solvent.

### 3. Intracellular reactions and evidence

The stock registry contains 40 candidate rules. Baseline has 17 active rules and 12 mobile fields. Exploratory mode has 37 rules and 25 fields, increasing to 39 rules and 26 fields with antigen. The excluded epithelial rule is retained for a separate tissue comparator. New JSON rules are exploratory until explicitly reviewed. Signaling updates occur every 2, 10 or 20 simulated seconds. Effective receptor binding, competition, recycling, transcription and protein turnover have different time constants. Splitting these updates introduces sampling sensitivity.

| Evidence and context | Interpretation in the model |
| --- | --- |
| [Rodda et al., mouse LN](https://doi.org/10.1016/j.immuni.2018.04.006) and [Jarjour et al.](https://doi.org/10.1084/jem.20132409) | Stromal subtypes and MRC/FDC continuity inform hypotheses about LT, TNF, CXCL13 and lymphocyte interactions. |
| [Mechanics drive lymph node expansion](https://doi.org/10.1038/s41590-022-01272-5) | Stromal mechanics, deformation and mechanosensitivity motivate effective feedback. |
| [Immunity, 2011](https://doi.org/10.1016/j.immuni.2010.12.016) | Negative IFN-γ influence on lymphatic identity and JAK1/STAT1 response. The basal IFN-γ source is a hypothesis sampled from the mixed T-cell detection fraction. Neither secretion nor naïve-cell specificity follows from that fraction. |
| [Immunity commentary, 2011](https://doi.org/10.1016/j.immuni.2011.01.005) and [Immune Network review, 2014](https://doi.org/10.4110/in.2014.14.4.182) | Competing pro- and anti-lymphangiogenic signals motivate the network. Commentary and review diagrams supply no numerical calibration. |
| [Nature Communications, 2015](https://doi.org/10.1038/ncomms7196) | IL-4 and IL-13 effects on LECs enter as exploratory transfers from airway and culture contexts. |
| [Mucosal Immunology, 2017](https://doi.org/10.1038/mi.2017.76) | Direct IL-17A effects and a separate epithelial VEGF relay can have different signs. The comparison does not add corneal epithelium to a node. |

Additional mechanisms include CXCL12, S1P, oxysterol guidance, BAFF, VEGF-A/C, integrins, contact ligands, purinergic conversion, costimulation and checkpoint signaling. See `v10/catalog.js` for all effective reactions and their evidence categories. The IFN-γ, VEGF, IL-4/13 and IL-17A virtual exposures are consistency tests of implemented signs. They cannot independently validate the laws from which they were generated.

An optional antigen pulse starts after soluble equilibration. Local antigen, presentation, TCR and BCR proxies, costimulation and T-cell help drive continuous activation and differentiation scores. The current program has no receptor repertoire, clonal selection, verified fate assignments or germinal-center lineage model. A positive score does not establish differentiation.

### 4. Conditional expression and molecular calculations

```sh
python v10/prepare.py --catalog
python v10/molecular.py v10/results/molecular.h5 --genes all --platform CPU
npm run build
```

The first command downloads pinned public references and regenerates the RNA model. Omit `--catalog` to skip the additional database resources. It uses GSE173778 control singlets and the full count matrix, excludes expression proxy genes from targets, fits multi-output ridge regression and holds out a batch. The JSON table exposes detected training targets, and HDF5 retains the complete fitted target panel. A snapshot fit is read-only. Holdout RMSE is measured using RNA-derived features. Simulation state variables have a different distribution, and neither temporal accuracy nor a general advantage over cell-type means is established.

The optional catalog screens all CellChatDB.mouse records, expands complexes, compares them with the LIANA OmniPath mouse consensus snapshot and attaches mouse Reactome annotations via sigora. Transcript detection and database agreement do not establish secretion, spatial proximity or causation. Search filters only affect display. The CSV export includes the complete filtered set. Review additional terms in [THIRD_PARTY.md](THIRD_PARTY.md).

The molecular command uses 250 Langevin steps at 0.005 ps per step for each available mouse structure. It saves sampled coordinates, potential energy, aligned RMSD, radius of gyration and a Stokes–Einstein diffusion estimate. The Cα model uses bonded restraints, native contacts, repulsion and screened charge. It is a short numerical pilot with an assumed viscosity, unsuitable for claims about binding affinity, equilibrium or catalytic activity. The optional delay uses `r²/(6D)` for mapped proteins only. The browser has a separate single-protein demonstration.

The kinase inventory has 547 unique accessions and the distributed subset contains 136 mouse AFDB structures. To try obtaining more structures, run `python organ/structures.py private/cif --mirror --fill --output private/mouse-af.json` and inspect the download log and validation checks. Use `--models private/mouse-af.json` in the molecular command. The separate site-prediction table requires its original files and `organ/afk.py`. Missing structural and phosphosite evidence remains missing.

## Bring your own data

### Cell atlas, single-cell and spatial tables

Use the example headers in `atlas/templates/`. Each row represents one cell, spot or cell-type summary. Map stable IDs, sample, labels, units, x/y and genes in **Data integration**. Raw counts require the full library total. Limit CSV files to 85 MiB before decoding. For large matrices use Python locally.

```sh
python atlas/convert.py private/mouse.h5ad private/cells.csv --kind sc --label cell_type --sample animal --all-genes
python v10/omics.py private/mouse.h5ad private/reference --label cell_type
```

The Python model requires finite, nonnegative counts in X, unique gene symbols and positive library totals. Use `obs.total` when X contains a subset. Upload the generated `prior.json` under **Signaling → Add data or rules**. Use labels T, B, DC, Mac, FRC, LEC, BEC or Pericyte. Unsupported labels remain reference annotations.

### Registered spatial data

Use `v10/examples/registered.json` for the schema. It is a synthetic example. Coordinates are center-relative material coordinates in µm. Each positive measurement scales local secretion or permeability using a truncated Gaussian and bounded relative normalization. Zero counts are treated as unknown. Supply registered sections for the correct model scale. The loader does not infer a 3D registration or assign B and T locations from the file.

### Additional reactions

Download or edit `v10/examples/extension.json`. A signal has a unique ID, source weights and transport or contact mode. A reaction names a ligand, receptor complex, receiving types, affinity, effects and evidence key. Use `via` for a required intermediate and `block` in the experimental configuration to attenuate it. Duplicate binding events share occupancy. Custom signals do not become empirically established by loading them.

The last CLI argument to `experiment.js` is a JSON object with optional `cfg`, `ref`, `atlas`, `spatial`, `extension` and `forecast` entries. The command-line F, P, M and evidence arguments take precedence. A registered input requires `cfg.mode` set to `twin`. Use a different output directory for each parameter set.

### Predict a later time point

```sh
python v10/omics.py private/future.h5ad private/paired --pair private/earlier.csv --seconds 600 --split animal --holdout mouse07
```

The first CSV column must match the observation ID of the later RNA sample. Remaining columns contain earlier, measured features in compatible units, for example ERK, AKT, NFkB, proximal, CCR7, CXCR5, STAT1, contacts, speed, flow or field.CXCL13. The user is responsible for valid temporal alignment. Do not pair unrelated cells by row order. Reserve entire animals or experiments for testing and use training-only preprocessing.

Load the generated `model.json` in exploratory mode. Feedback requires an explicit checkbox, a positive horizon divisible by the signaling interval and at least one regulated ligand or receptor. Bounded effects enter only when the horizon has elapsed. No paired biological training set is provided.

## Verification and retention

```sh
python tests/network_omics.py
python tests/atlas_convert.py
python -m pip install playwright
python -m playwright install chromium
python tests/network_browser.py
```

The offline test checks the actual standalone bundle and exports. Use a local system Chromium installation or the Playwright browser. For each scientific run retain the repository commit, source data hashes, Python package versions, settings, seed hashes and complete observation history. Never publish identifiable inputs or restricted data by committing a built HTML file. The browser processes imported data locally. Exported sessions can contain original tables.
