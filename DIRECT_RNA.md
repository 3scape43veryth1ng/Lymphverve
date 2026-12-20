# Human lymph node RNA and tissue maintenance · version 18

**Lymphverve was created by Hyeonjun Jeon (KAIST).**

[Version 19 Windows and source workflow](WINDOWS_STUDY.md) · [Tabula export metadata](v19/tabula.json)

## Evidence status

**The large human atlas study is pending.** The release environment retrieved the official dataset identifiers and release metadata. It could not download the large H5AD bodies. Counts below come from the [NIH NLM catalog snapshot](https://github.com/NIH-NLM/cellxgene-harvester/blob/d5f51127f6b70e76a97eaf95bb6ef3edd73c77d8/2026-08-03-run/all_datasets_complete.csv). The [HCA release history](https://github.com/DataBiosphere/data-portal/blob/main/docs/dcp-updates.mdx) identifies the primary projects. [The manifest](v18/catalog.json) records the source versions, direct CELLxGENE URLs and project links. A file URL or project registration conveys no information about how many usable cells of each subtype will survive filtering.

| Source | Catalog rows | Intended use |
|---|---:|---|
| [Tabula Sapiens](https://cellxgene.cziscience.com/collections/e5f58829-1a66-40b5-a624-9046778e74f5) · [HCA project](https://data.humancellatlas.org/explore/projects/10201832-7c73-4033-9b65-3ef13d81656a) · [H5AD](https://datasets.cellxgene.cziscience.com/6dd28080-1d36-4905-8b44-a9954a4438a2.h5ad) | 129,062 | LN release with secondary flags, analyzed separately |
| [Domínguez Conde et al.](https://doi.org/10.1126/science.abl5197) · [HCA project](https://data.humancellatlas.org/explore/projects/04e4292c-f62f-4098-ae9b-fd69ae002a90) · [H5AD](https://datasets.cellxgene.cziscience.com/09a381ce-feaf-48c8-a928-58f6768f4265.h5ad) | 329,762 across organs | Filter to primary LN rows. Immune enrichment limits tissue composition inference. |
| [Xu et al. HCA integration](https://doi.org/10.1016/j.cell.2023.11.026) · [CELLxGENE](https://cellxgene.cziscience.com/collections/854c0855-23ad-4362-8b77-6b1639e7a9fc) · [H5AD](https://datasets.cellxgene.cziscience.com/19dd2dfa-c149-4980-8f03-76eed57cf9fb.h5ad) | 124,440 | Secondary harmonized LN cohort, analyzed separately |

Downloads use the CELLxGENE distribution of each named study. These are processed H5AD releases. The HCA portal's project-native files have not been downloaded or checked for identity with those releases. Never sum the counts as independent cells. Different observation IDs can still refer to the same underlying biological cell across studies. Vaccinated nodes, cultured sections, partially depleted tissue and mixed-cell Visium spots cannot be silently substituted for primary resting single cells. Normal disease metadata alone cannot exclude immune activation or sampling bias.

## Run on Windows or macOS

Use Python 3.11 or newer and Node.js 22.12 or newer. Allow space for several GB of source data, plus working memory for the marker panel and graph. Extract the bundle into a writable directory. Open **Human-RNA.cmd** on Windows or run **bash Human-RNA.command** on macOS. Option 1 attempts the three studies independently. Option 2 reads a local CELLxGENE-schema H5AD. The launcher installs dependencies into a local environment. Preparation can run without Node.js. Option 4 resumes from a prepared folder. The simulator performs one seed at a time on CPU.

For a source checkout, build the viewer with the commands in [README](README.md). The command-line equivalent in a Python virtual environment is

```sh
python -m pip install -r v14/requirements.txt
python v18/run.py --collection tabula immune
python v18/run.py --collection hca --include-secondary
```

To use a local file, choose its most informative author annotation column where available.

```sh
python v18/run.py --input my-study.h5ad --label cell_type --prepare-only --out private/new
python v18/run.py --prepared private/new/local --seeds 301 302 303
```

Outputs go to a timestamped folder under `private/v18` by default. A blocked download, invalid HDF5 file, missing tissue or primary flag, non-count matrix, missing ID or repeated selected ID cannot trigger a fallback cohort. Files retain their dataset version names in `private/v18/original`. Catalog checks cover file format, row count, embedded dataset ID when present and version name. The computed SHA-256 identifies the local file. It is not an independently published integrity digest. Recheck provenance and the annotation column before biological interpretation.

| Local output | Content |
|---|---|
| `cohort.json` | Open with **Load human cells** in the human viewer. Each starting agent links to a distinct zero-based source row. The selection displays measured marker levels and any model interpolation separately. |
| `observations.csv.gz` | Private mapping from H5AD observation ID to row, donor code, author label, model group, state, pseudotime and root sensitivity |
| `audit.json` | Source digest, eligibility, donor concentration, missing markers, subtype coverage and per-gene detection |
| `*-neighbors.npz` | Weighted, undirected expression edges, eligible indices and roots for each supported group. Indices are zero-based positions in the retained cohort. |
| `report.html` | Interactive seven-day time courses, final decisions, subtype markers and missing evidence |
| `population.csv`, `lineage.csv`, `structure.csv`, `decisions.csv` | Open-system balance, T and B ledgers, spatial thresholds and maintenance tests |
| `runs/full-*/` | Per-seed maps in material coordinates, tracer and portal accounting, event summaries and arrival follow-up |

## Observation and trajectory rules

1. Read the H5AD observation index, human species, lymph node tissue, normal disease status and primary flag. Recognized spatial assays and predicted doublets are excluded. Primary status is required by default for local and cross-tissue inputs. The pinned Tabula tissue export accepts secondary rows. The HCA integration requires explicit secondary selection in the v18 command line. The explicitly named pilot uses its own digest, study tissue fields and doublet call. Each input is analyzed on its own. Selected observations can have identical marker values because of biological similarity or sparse detection.
2. Stream raw/X or X in blocks, check nonnegative integer counts and normalize against the full library. The viewer stores log1p of counts per 10,000 on a 151-gene panel when available. Source H5AD files remain local for whole-transcriptome analysis. In the pilot, the original library total includes features outside the archived subset. The optional bundled pilot viewer also checks the full 10,237-feature sparse lookup against every selected marker.
3. Map author labels or ontology terms to GC B, Tfh, Tfr, FDC, TRC, MRC, CXCL12-expressing reticular, perivascular reticular and general FRC states. A generic fibroblast or Treg label stays generic. Genes are readouts and input signals. A marker in isolation cannot assign a rare cell type. Zero annotations, an absent feature and zero detected counts have distinct meanings.
4. Build separate B including plasma, CD4 including regulatory T cells, CD8 and stromal graphs. Each requires five available markers and eight observations with two or more detected markers. Project scaled markers onto up to ten principal components. Symmetrize a 12-nearest query after dropping self edges. Take shortest distance to the nearest of at least three eligible naive roots and scale by the 99th percentile. Withhold thirds of the roots to measure coordinate sensitivity. Disconnected and unsupported rows stay blank. An optional stromal origin requires an exact author label via `--stromal-root` and a justification via `--root-evidence`. The analyst must verify that evidence. The default has no stromal origin.
5. Marker graphs are cross-sectional. They can reflect donor, assay, tissue site or selection biases. CD4 proximity does not establish a Tfh to Tfr conversion. Pseudotime is not a clock, RNA velocity estimate or fate probability. The browser samples a large graph for drawing only and keeps the selected cell's neighbors. Filtering the view does not refit the graph.

## What changes in the simulation

The primary run uses the released 3D geometry, open trafficking, stromal feedback and compliant bulk mechanics with no residual antigen depot. Initial positions come from a separate human spatial section and projected stromal marker fields. There are no registered 3D positions for the dissociated cells. The marker responses use the transformed value x/(1+x). Receptor sensitivity blends 65% type prior with 35% observed response where available. Every ten minutes the model can interpolate a receptor response toward a graph neighbor based on local cues. The original RNA remains immutable. There is no learned differentiation model.

Local Tfh markers contribute to helper input. Annotated Tfr cells can attenuate helper activity via their CTLA4, FOXP3, TIGIT and IL2RA score. S1PR2 detection increases the modeled restraint term for GC and Tfh up to 25%. Live FDC and FRC subtype marker scores can increase local stromal program targets. The background fields remain dynamical spatial estimates even when no matching cell was captured. These are explicit hypotheses in [the signal model](v18/signals.js), [tissue feedback](v15/feedback.js) and [maintenance model](v17/maintenance.js). Protein activity, spatial registration and the gains have not been fitted to independent human data. Individual FDC and FRC birth, death and lineage conversion remain unmodeled. Their fixed agent counts cannot be evidence of homeostasis.

Incoming agents draw a type and state from the eligible supply. They have no observed donor, RNA record or pseudotime. HEV entry cannot directly replace GC, Tfh or Tfr cells. No starting RNA is copied into a daughter. This makes the decay of measured coverage visible. Without a validated state-transition mechanism, loss of these specialized states is expected over long runs. The blood supply and packing assumptions from [version 17](MAINTENANCE.md) remain provisional. Seeding new runs tests numerical variation within an input cohort. Independent donor validation remains necessary.

## Completed technical pilot only

A [stratified public subset](https://github.com/christopher2026/Spatial-Immunology-Atlas-Pipeline/tree/29bcbb097c62dfbb4387d03045df58f826b28a09/assets/test_data) of the [cell2location study](https://doi.org/10.1038/s41587-021-01139-4) yielded 225 distinct LN observations from 500 records, spanning six donors. The largest donor supplied 148 cells. The panel matched 148 genes. Of 106 ordered cells, 30 belonged to the B graph, 44 to CD4 including Treg and 32 to CD8. Excluding the largest donor left 4, 2 and 2 eligible naive anchors respectively. The stromal graph has 96 edges among 15 eligible cells and no validated root.

Only one cell had a GC B label. Twelve had a Tfh label, of which eleven were ordered. Two FDCs came from one donor. No Tfr or FRC subtype was annotated. S1PR2 was undetected in the one GC B cell, IL21 in all 12 Tfh cells and CXCL13 in both FDCs. These observations are insufficient to infer absent signaling. Reusing them can magnify dropout as well as donor bias.

| Seed | Starting agents | Entries | Exits | Losses | Day 7 | Measured remaining | Relative volume | B / T / GC B / Tfh |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 301 | 225 | 382 | 487 | 11 | 109 | 89 | 67.9% | 1 / 8 / 0 / 0 |
| 302 | 225 | 365 | 479 | 7 | 104 | 89 | 66.7% | 1 / 5 / 0 / 0 |
| 303 | 225 | 337 | 445 | 8 | 109 | 90 | 68.7% | 2 / 9 / 0 / 0 |

There were no divisions. No remaining agent had a rooted coordinate at day 7. Every seed lost more B and T cells through egress than it admitted. The mass ledger closed at every sample. Population and volume failed the existing days 5–7 test in all three runs. Each must stay within 10% of start with absolute linear drift at most 2% of start per day. The small cohort cannot calibrate actual human traffic.

There were **zero evaluable initial regions** of each kind at all three tested threshold settings. The synthetic organ has 3,991 voxels for just 225 observations. We retained the original neighborhood minimum of 12, six connected voxels, 55% B or T fraction and two weighted GC-like agents. Persistence requires Dice ≥0.50 and at least half of starting foci matched one-to-one at IoU ≥0.25 throughout days 5–7. Multiple B foci also require at least two matches. These tests report unavailable when the initial condition is missing. No statement about biological persistence follows from this pilot.

[Decisions](v18/pilot/decisions.csv) · [Trajectories of counts](v18/pilot/population.csv) · [T and B ledgers](v18/pilot/lineage.csv) · [Spatial diagnostics](v18/pilot/structure.csv)

### Reproduction

The [pilot source manifest](v15/sources.json) gives the archived `sub.h5ad` URL and SHA-256. To recreate the technical pilot and the optional offline research viewer, use the following commands from a checkout with npm dependencies and an active Python environment.

```sh
python -m pip install -r v15/requirements.txt
python v15/prepare.py --fetch
python v18/run.py --pilot private/v15/raw/sub.h5ad --out private/v18
npm run build:research
python v18/test_atlas.py
npm test
```

The version 17 study without a direct cohort argument is preserved for historical reproduction. Its 53,275-agent reference-transfer results cannot be interpreted as a direct RNA experiment. The v18 runner always provides a validated direct cohort.
