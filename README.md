# Lymphverve

**Lymphverve was created by Hyeonjun Jeon (KAIST).**

## Human lymph node study · version 19

[Windows launcher, source commands and interpretation](WINDOWS_STUDY.md) · [Pinned H5ADs](v18/catalog.json) · [Tabula release check](v19/tabula.json)

The portable Windows build includes Python and Node.js. Extract it under `D:\2_` and open **Run-D.cmd**. For a source checkout use `python v19/study.py` after installing the [dependencies](v14/requirements.txt). The workflow prepares three cohorts separately, checks one observed row per initial cell, then runs seeds 301–303 for seven days. It writes an offline report for each completed study.

The archived CELLxGENE metadata mark every row of the Tabula Sapiens lymph node export as secondary. The previous default filter would have removed the entire file. Version 19 handles this export separately, checks the release and records the original flags. **Acquisition and biological results are pending.** The pilot below remains a software check.

## Per-cell human RNA · version 18

[Methods, study sources and results](DIRECT_RNA.md) · [Dataset manifest](v18/catalog.json) · [Seven-day technical checks](v18/pilot/decisions.csv)

Each starting agent in a direct cohort uses its own H5AD observation. The browser keeps 53,275 Tabula Sapiens metadata rows separate from measured RNA. New agents have a modeled state and no observed RNA. The 225-cell pilot failed the population and volume checks. It had too few observations to evaluate initial B follicles, T regions or GC structure. The large CELLxGENE and HCA files still require acquisition. Their catalog sizes are unverified biological sample sizes.

On Windows use **Human-RNA.cmd**. On macOS use **bash Human-RNA.command**. The launcher prepares each study separately, runs seeds 301–303 for seven days and writes an offline report. See [system requirements and commands](DIRECT_RNA.md#run-on-windows-or-macos).

## Historical human tissue maintenance study · version 17

[Seven-day results and methods](MAINTENANCE.md) · [Per-seed outcomes](v17/outcomes.csv) · [Assay support](v17/assays.json) · [Source](v17/maintenance.js)

The 3D human node now draws circulating lymphocytes from blood concentration and perfusion. Effective HEV area controls wall encounters. Human spatial RNA initializes FDC and reticular programs. GC-like B and Tfh cells respond to S1P and local support. The model lost initial homeostasis and region overlap in all three baseline seeds. Inspect the individual contributions of supply, local division, egress and tissue loss.

Use **3D node → Anatomy → Blood, stroma & GC**. Choose **FDC program** or **TRC program** in the color menu. Historical version 17 experiments borrowed RNA profiles. The current viewer has removed this transfer. See [reproduction steps](MAINTENANCE.md#test-design-and-reproduction).

## Human traffic study · version 16

[Seven-day results, sources and reproducible methods](TRAFFIC.md) cover HEV admission, access to paracortical sinuses, S1P-dependent crossing and flow capture. Updating the exit model increased six-hour egress. Both tested HEV rules failed to preserve the initial cell population and regional organization over seven days. Use **Anatomy → Traffic** to compare **Cortical · S1P** with the previous volume. The version 16 reference-transfer cohort is a historical comparison.

## Research principle

**Preserve the initial anatomy. Release the positional instructions. Measure what happens next.** Start with a capsule, lymphatic channels, a blood supply, HEV, stromal structure and evidence for initial B, T and germinal center distributions where available. Once initialized, allow the organization to change through physical, chemical and cellular interactions. Report loss of structure, expansion and failure of homeostasis. Do not tune them away by restoring target counts or locations. [Research design and limits](LOCAL_NODE.md) · [Automated release checks](tests/volume.test.js).

The **human lymph node** workspace opens on a whole 3D organ with a cutaway, tissue feedback and GLB export. The shape, vessel branching and spatial registration are modeled. The **Visium section** tab preserves the measured 2D coordinates. The source build includes 53,275 human Tabula Sapiens annotation records and derived fields from 3,991 shared Visium spots. A separate research build adds 225 measured LN profiles from a public stratified sample, expression graphs, gene lookup and a spot count panel. The pilot opens separately from the metadata cohort. [Study preparation and historical six-hour checks](LOCAL_NODE.md) · [CELLxGENE and local imports](HUMAN.md).

The **mouse** workspace retains the separate multiscale, recirculation and molecular experiments. A mouse transfer view in the human workspace estimates reference expression from mouse count tables using one-to-one orthologs. All human coordinates assigned to dissociated cells are modeled.

This is research software. The anatomy is generated, the rate constants are partly hypothetical, and a detected cluster is an operational endpoint. The software has no clinical use.

## Run locally

Install Git and Node.js 24 LTS with npm. Node.js 22.12 or newer supports the required JSON import syntax.

```sh
git clone https://github.com/3scape43veryth1ng/Lymphverve.git
cd Lymphverve
npm ci
npm run build
npm test
```

Open **Lymphverve-Human.html** in a modern browser. This offline simulation needs no Python, server or GPU. For a human-only build use `npm run build:human`. The optional local importers are `Human-import.cmd` on Windows and `bash Human-import.command` on macOS. They require Python 3.11+ and a connection to install dependencies.

To prepare the optional RNA study locally in a Python 3.11+ virtual environment, run the following commands after `npm ci`. Open **Lymphverve-Human-RNA.html**. This explicit build includes the selected public study records in the output HTML. Keep downloaded study files out of Git.

```sh
python -m pip install -r v15/requirements.txt
python v15/prepare.py --fetch
python v18/atlas.py --pilot private/v15/raw/sub.h5ad --out private/v18/pilot
npm run build:research
```

For the previous mouse experiments, open **Lymphverve-Network.html** in a current Chromium browser. The file contains the UI, workers, fonts and built-in references. No local server, GPU or data upload is required. For a clean clone the optional trained RNA model, candidate catalog, MD summary and experiment recordings start empty. See [Research guide](NETWORK.md) to reproduce them locally.

Windows users can set the project folder when cloning in PowerShell.

```powershell
git clone https://github.com/3scape43veryth1ng/Lymphverve.git "D:\2_\Lymphverve"
Set-Location "D:\2_\Lymphverve"
npm ci
npm run build
```

On macOS the corresponding clone command is `git clone https://github.com/3scape43veryth1ng/Lymphverve.git ~/Projects/Lymphverve`. Run npm from the cloned directory. Use `git pull --ff-only` to update a clean working copy, then reinstall and rebuild if dependencies changed. Keep personal inputs in `private/`. Never publish an HTML bundle or session file containing restricted data.

## Mouse multiscale experiments

See [mouse and human atlas sources](ATLAS_SOURCES.md) for coverage, tissue provenance and limits on cross-species transfer.

Open **Recirculation** and choose **Multiscale · v13**. Click a cell, select **Microdomains** or **Cell fate**, and compare its measured reference with estimated signaling. **Visium + GC seeds** represents prior stimulation. Keep **Visium · released at 0 h** for a primary challenge. **Circulation & physics** contains the organ count, automatic transit through other LNs, the splenic route, transport accuracy and a local profile import. See [the multiscale guide](MULTISCALE.md) for definitions, validation limits, input format, study reproduction and results.

Use **Early naive profiles** for the new thymus and marrow supply. **Cell trajectory** shows a selected lymphocyte across recorded visits. Compare its root-relative pseudotime with physical elapsed time and export its state history. The [trajectory notes](MULTISCALE.md#new-emigrants-and-pseudotime) document the sampling criteria and uncertainty.

## Seven-day studies

Open **Recirculation** and choose a recorded experiment if available, or select **Run simulation**. Compare an anatomical start with a mixed start, change FRC seeds and follow cell identities through blood and lymph. The time slider uses recorded 3D frames. Click a cell for lineage, clone, return visits and relative expression scores. Use **Save trajectory** for the current experiment. The top bar exports the separate two-second model.

See [Recirculation and challenge](RECIRCULATION.md) for the single-pool v12 model, sources, limitations, headless runs, controls and 14-day follow-up. The fast solver uses a three-dimensional material lattice with stochastic cell exchanges. It does not run the two-second molecular model or use its trained RNA predictions.

## Two-second model and homeostasis

The **Homeostasis** tab shows admitted and waiting lymphocytes, T and B exits, relative tissue volume, spatial mixing and pair persistence. The open model couples HEV supply to wall area and chemokines, lymphatic capture to S1PR1 and flow, and strain to packing and stromal tension. The initial cell count does not control recruitment. No hard floor limits contraction. The settings under **Signaling** retain the legacy equations for paired comparisons.

See [Homeostasis experiments](HOMEOSTASIS.md) for assumptions, literature, independent boundary controls, the six-hour seed grid and the 18-hour continuation. A B-rich peak is insufficient to diagnose a germinal center. The two-second engine omits clonal selection. The separate multiscale solver uses an exploratory affinity variable.

## First experiment

1. In **3D model**, pause the run. Rotate with a drag, zoom with the wheel and select a single cell. Turn on the FRC network and inspect a soluble field.
2. In **Signaling**, select the cell or a nearby endothelial patch. Compare local concentration, receptor occupancy, effective response and downstream variables. The evidence table explains which rules are active.
3. Choose **Anatomy at time zero** to test maintenance or **Mixed · emergence** to test formation. Keep **Baseline** and zero antigen for a resting experiment. Set an FRC seed, placement seed and motion seed independently. Use **Apply and restart**. A crossed seed uses a different initialization procedure from the single seed on the 3D page.
4. Inspect the **2D section** next to a mouse PBS Visium reference. Change the plane, depth, thickness and hexagon pitch. The tissue and section have independent coordinate systems.
5. In **Data integration**, map labels and inspect proposed weights before starting a data-informed run. Open **Kinome** to inspect curated mouse proteins and available Cα structures.

## Research and source layout

- [NETWORK.md](NETWORK.md) covers model assumptions, evidence, data formats, commands and interpretation.
- [THIRD_PARTY.md](THIRD_PARTY.md) identifies external assets, terms and source records.
- `v13/` contains the multiorgan circulation, soluble transport, branch growth, atlas projection and validation studies.
- `v12/` contains the multi-day circulation model, pulse response, 3D replay and verification scripts.
- `v11/` contains the open boundary model, homeostasis panel, controls and spatial audit.
- `v10/` contains the extensible reaction engine, tissue coupling, English dashboard, optional RNA and molecular calculations, and paired experiment analysis.
- `organ/`, `atlas/`, `boundary/`, `naive/`, `mouse/`, `interaction/`, `follicle/` and `study/` contain the shared physical, analysis and visualization code. `src/` and `scripts/` retain the original prototype. Start with `v10/app.js` for the browser or `v10/experiment.js` for a batch.
- The source for older editions is included for study and modification. Some historical screens and tests preserve the original Korean strings. Historical builds can require separately generated archives. Tests that read an absent legacy archive report an explicit skip. The supported release is the English network build.
- `tests/` includes physical invariants, evidence and timing checks, atlas conversion, browser interactions and reproducibility checks.

## Reuse and credit

You may use, modify, distribute, host and sell Lymphverve, including in closed-source applications, under the [Lymphverve Attribution License 1.0](LICENSE). The license requires creator credit for uses and for shared results. Keep the license and original credit, identify modifications separately and include this line in products, publications, figures, datasets and presentations using Lymphverve.

> Lymphverve was created by Hyeonjun Jeon (KAIST).

For private use, retain the credit in the software or internal project records. Use [CITATION.cff](CITATION.cff) to cite the software and record the commit, parameters, inputs and seeds. The custom license has no OSI certification. The affiliation identifies the creator and implies no institutional endorsement. External materials retain their own terms.
