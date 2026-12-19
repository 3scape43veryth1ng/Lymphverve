# Human imports and the v14 section reference

**Version 15** opens on a whole-node model. See [3D methods, release controls, observed RNA and current experiments](LOCAL_NODE.md). This document describes the original v14 section model and the importers that remain available. The v14 closed-sample results apply only to that earlier solver.

**Lymphverve was created by Hyeonjun Jeon (KAIST).**

Open **Lymphverve-Human.html**. A clean checkout builds this standalone file with `npm ci` and `npm run build:human`. The default `npm run build` also builds the mouse workspace. No user files are embedded by the human build.

## Explore an experiment

1. **Human LN** opens with all 53,275 human observations. Filter by site or donor before interpreting an aggregate. Different donors do not sample the same set of sites. Click a cell, drag to rotate, shift-drag to pan and scroll to zoom. Group buttons change visibility only.
2. **Spatial prior** draws a location from the matching spatial abundance distribution at time zero. **Mixed** draws uniformly over capture spots. Change the seed to repeat a draw. Both runs retain the same heterogeneous tissue sources. Region names do not enter the motion equations.
3. Play, pause or step one minute at a time. Compare CXCL13, CCL19, CCL21, CXCL12, BAFF and relative pressure. **Release tracer here** adds one unit of passive solute. The clock and the selected cell's displacement refer to simulated time. Changing the cohort, seed or start resets the run.
4. **Visium section** shows the reference XY plane. Choose the GC score, cell fractions, marker means, anatomical labels, modeled column occupancy or tracer. Counts include the modeled thickness. This is a projection through the simulated volume. The cluster mean is shared by all spots in its expression cluster.
5. **Save cell map** exports a complete cohort snapshot. **Export** saves the selected track since selection, the section table or the mouse projection depending on the tab. Model positions are in micrometers. Observation numbers are local, one-based and stable within the same input. A cell and its reference RNA retain their identity across time.
6. **Mouse transfer** compares mouse RNA with human type references without overwriting the human cohort. Original mouse coordinates have no registration to the human tissue section.

## What is measured

| Layer | Evidence | Interpretation |
| --- | --- | --- |
| Cell records | [Tabula Sapiens v1](https://doi.org/10.1126/science.abl4896), [author metadata](https://github.com/czbiohub-sf/tabula-sapiens/tree/bdc14ec6befc32f92e4c53823cd4471d777eba73/paper1/Fig3), [CZ CELLxGENE collection](https://cellxgene.cziscience.com/collections/e5f58829-1a66-40b5-a624-9046778e74f5) | Selecting `tissue == Lymph_Node` yields 53,275 unique rows from 503,886, with 29 author annotations and 3 donors. Each row becomes one agent. Counts and detected genes describe sequencing depth. Per-cell expression is absent in this metadata table. |
| Site and clonotypes | Original anatomical position, donor, method, Supplementary Table 6 | 8,683 inguinal, 4,700 supradiaphragmatic and 39,892 unspecified. Case and one spelling variant are harmonized. A catalog-wide site label overstates coverage. There are 1,349 linked records with donor-qualified local clone codes. An unlinked record has unknown clone membership. No receptor sequences are distributed. |
| Section | [10x V1 Human Lymph Node](https://www.10xgenomics.com/datasets/human-lymph-node-1-standard-1-0-0), [abundance results](https://github.com/AidaKhaleghi/lymph-node-spatial), [cluster means](https://github.com/qkrvlfg123/visium-lymph-node-spatial) | Barcode join across spatial tables retains 3,991 of 4,035 in-tissue spots. The 34 cell2location lower-quantile abundances are estimates. Sum-normalized ratios are descriptive. RNA values for 26 markers are normalized means across each of 10 clusters. |
| Regional readouts | [Lymphoid tissue analysis](https://github.com/flalix/cell_cell_communication/tree/b245f75209c9ba4dc742de88882dfef18f1cc53f/lymphoid_tissue), [cell2location](https://doi.org/10.1038/s41587-021-01139-4) | Twenty region annotations include T–B borders, follicle mantle, paracortex, GC light and dark zones, and a technical region. The reference pools 20,480 mLN, 7,455 iLN, 7,446 tLN, 29,705 tonsil and 8,174 spleen cells. Only summaries are used from this panel. |
| Type expression | [CellWarp](https://github.com/sriramdevadas/cellwarp/tree/62ce95f8fd8833be7b8cda702c81495221ea1464), [CZ CELLxGENE Census](https://chanzuckerberg.github.io/cellxgene-census/) | Cross-tissue Tabula Sapiens and Tabula Muris Senis type means, plus a separate pooled Census comparison for 12 overlapping types. The source's RV9 “HCA” name refers to pooled Census data. These are distinct from the Domínguez Conde Global file. |

The [input manifest](v14/sources.json) pins public files by revision and SHA-256. The embedded LN data come from author tables and published derivatives. Live Census queries and full CELLxGENE H5AD downloads are optional. No direct API response is bundled. The 53,275 observations are a composite sample. They cannot establish the total number, packing density, health or donor-specific arrangement of cells in a whole human node. The spatial specimen has GC-rich regions and cannot by itself define an antigen-free baseline.

## Bring in actual human RNA

On a personal computer, install Python 3.12 and use **Human-import.cmd** on Windows or `bash Human-import.command` on macOS. The menu offers an existing file, a Tabula Sapiens LN download, a [Domínguez Conde et al.](https://doi.org/10.1126/science.abl5197) Global download or a Census query. It installs dependencies in an isolated folder inside `private/human`. Large H5AD downloads may require several GB. Menu option 4 requires a compatible TileDB-SOMA installation. Use H5AD if this library is unavailable on your platform.

Select the generated JSON with **Load human cells**. This replaces the active cohort. **Restore Tabula Sapiens** returns to the bundled records. The browser does not upload inputs. Files in `private/` are excluded from version control. Follow each dataset's consent and use conditions. Author-supplied labels and custom files may contain sensitive fields.

For reproducible command-line use, run the following from the project root in an activated Python 3.11+ environment. Each command uses a distinct output.

```sh
python -m pip install -r v14/requirements.txt
python v14/import_human.py --input my_cells.h5ad --out private/human/local.json
python v14/import_human.py --collection tabula --out private/human/tabula.json
python v14/import_human.py --collection immune --out private/human/immune.json
python -m pip install cellxgene-census==1.18.0
python v14/census_ln.py --list
python v14/census_ln.py --dataset 18eb630b-a754-4111-8cd4-c24ec80aa5ec --out private/human/tabula-census.json
```

The dataset ID above identifies the cataloged v1 entry. Check the list for IDs present in the chosen release. The Census importer defaults to release 2025-11-08. Repeat `--dataset` for multiple IDs, omit it for all eligible datasets or select another release with `--release`. The importer uses the human RNA experiment and selects primary normal lymph node records. It intersects gene presence across studies, preserves dataset membership and namespaces donor labels by dataset. Different datasets can still contain overlapping donors. It uses the full Census `raw_sum` and `nnz` before reducing to the marker panel. The 300,000-cell and 200 MiB browser limits favor running distinct cohorts separately.

For a local H5AD, supply organism in obs or uns, plus tissue, disease, is_primary_data and cell_type or cell_ontology_class. An exact node name or the general UBERON:0000029 term is accepted. A specific ontology ID without its tissue name may require curation. The default excludes ambiguous tissue strings and non-primary records. Specify `--site "inguinal lymph node"` for an exact site, `--disease` for a separate cohort, or `--include-secondary` only after checking for duplicates. Caller-supplied incomplete annotations do not establish healthy tissue.

The extractor reads dense or CSR blocks of 1,024 rows and prefers raw/X over X. Provide human symbols in var.feature_name. It also recognizes mapped stable IDs. By default supply unnormalized counts. Use `--matrix X --logged` only for data already transformed as log1p counts per 10,000. The importer requests 97 marker genes and requires at least eight unique matches. Missing genes remain unavailable. The live network path needs access to the upstream APIs and file hosts, and schema or release changes may require supplying a local file.

## Dynamics and trajectories

The XY span is 5.92 × 6.74 mm between center extrema, using a nominal 100 µm Visium pitch. The 11,561 local edges join neighbors within 118 µm. Z clearance tapers toward the capture boundary and has a modeled maximum half-depth of 1,400 µm. Capture edges can truncate actual tissue. The section and the individual records come from different samples.

An equal-area graph approximates depth-averaged Darcy flow. Perimeter conductance connects to a unit-pressure reservoir, and endothelial abundance weights drains. The pressure solution balances net input and output to relative error below 10⁻⁶. Two 30-second substeps update soluble fields by pairwise upwind advection and symmetric diffusion with nominal D of 12 µm²/s, exchange and decay. The tracer has no production or intrinsic decay. Source estimates combine static abundance, reference ligand summaries and cluster RNA for CCL19 and CCL21. RNA provides relative weights, with no absolute concentration calibration.

Each mobile cell has a persistent stochastic velocity. Gradients of CXCL13, CCL19, CCL21 and CXCL12 contribute bounded drift with reference receptor weights. If measured, CXCR5, CCR7 and CXCR4 RNA modify those weights. A zero reading retains part of the prior because dropout is possible. A negative gradient of log(1 + projected occupancy) limits crowding. There is no target composition or follicle count. BAFF is an exposure readout. The IL-7 and CD40LG interaction summaries are stored as reference evidence only. This model does not infer active kinases or molecular binding from transcripts.

The human run is a closed short-horizon cohort with a static spatial scaffold. Recruitment, egress, division, FRC remodeling, adaptive immunity, validated human vessel anatomy, whole-kinome kinetics and atomistic dynamics remain outside this model. The mouse simulator retains separate experimental physics and turnover code. Its rates and protein models have no automatic human equivalent.

**RNA pseudotime** uses the imported B, CD4 or CD8 expression panel separately. At least five relevant genes, two detected markers per projected cell and five eligible labeled naive roots are required. The code standardizes expression with a variance floor, builds a Gaussian diffusion embedding with up to 96 centroids for large sets, and measures distance from the naive centroid. The 99th percentile scales the display. Missing roots yield missing values. The coordinate is fixed to the original RNA and cannot prove a developmental route, direction, transition rate or fate.

**State proxy** uses a separate root-relative calculation on 10 pooled B states with 62 markers and seven mesenteric LN T markers across four CD4 and three CD8 states. Broad labels take a spatial abundance-weighted average, naive labels retain zero and memory B labels retain their own reference. Context RNA likewise estimates a state mixture. Exposure and location change with model time. A change of neighboring spots is insufficient evidence of cellular differentiation.

## Mouse count tables and validation

Provide a UTF-8 CSV or TSV with `id`, all-gene raw library `total` and raw integer counts for mouse symbols or Ensembl IDs. Optional columns are `sample`, `cell_type`, `x` and `y`. Coordinates must be paired. IDs must be unique per sample. See [mouse cells](atlas/examples/sc_mouse.csv) and [mouse Visium](atlas/examples/visium_pbs.csv).

The intersection retains 16,091 one-to-one high-confidence Ensembl 115 orthologs after filtering. The portable 598-gene panel combines named markers and the top type contrasts in the two reference species. At least five matched input features are required. For each cell or spot, compare log1p CP10K to 14 multi-tissue mouse centroids by cosine similarity with a floor of one on each reference norm. Fewer than two detected genes or similarity below 0.35 yields an unassigned observation. The estimate is a weighted mean of the human counterparts of the three best matches, using a softmax coefficient of 12. The score margin indicates ambiguity. The coefficients are heuristic similarity weights. They do not resolve cell mixtures or provide calibrated uncertainty.

Run `npm run audit:human` to reproduce the simulation and transfer diagnostics. The output in `v14/results/` includes `audit.json` and `release.csv`.

* **Spatial check.** A GC score sums the DZ, LZ and pre-plasmablast B contributions and divides by total estimated abundance. AUROC is 0.949 against the [STAN manual annotation](https://github.com/osmanbeyoglulab/STAN/tree/4925a004df1336158b83580dc05ddc02a69b8b8d/resources/lymphnode_annotation) with 368 positives out of 3,991. The all-B score gives 0.742. Manual labels are withheld from the simulator. Both readouts share a single section.
* **Mouse single cells.** Of 7,235 GSE173778 PBS cells, 5,864 are annotated mature B, CD4 T or CD8 T. Collapsing predictions to B including plasma and T including CD4/CD8 gives 5,586 matches (95.3%) in this restricted subset, counting rejections as failures. The original labels never enter the fit. Only 32 of 172 migratory DCs map to DC. This check does not validate subtypes or human expression.
* **Mouse spatial check.** With Ms4a1 and Cd3e omitted simultaneously, predicted human reference MS4A1 and CD3E have Spearman correlations of 0.700 and 0.579 with their respective withheld mouse log1p CP10K values across 369 spots. This examines marker recovery within mouse data. Paired human experimental outcomes remain unavailable.

### Six-hour sensitivity analysis

The table shows means across seeds 301, 302 and 303. The B and T columns give Pearson correlations across spots between simulated lineage fractions and reference fractions at hour six. The B fraction includes plasma cells. Each comparison uses all 3,991 spots with empty simulated columns counted as zero. Peak occupancy is the maximum number of projected agents at one spot, averaged across the three runs.

| Start | Motion condition | B fraction | T fraction | Peak occupancy |
| --- | --- | ---: | ---: | ---: |
| Spatial prior | All guidance and crowding | 0.708 | 0.752 | 28.7 |
| Spatial prior | Remove density penalty | 0.411 | 0.525 | 221.7 |
| Spatial prior | Remove chemotaxis | 0.611 | 0.661 | 27.0 |
| Spatial prior | Omit CXCL13 guidance | 0.688 | 0.754 | 32.0 |
| Spatial prior | Omit CCR7 ligand guidance | 0.678 | 0.665 | 27.7 |
| Spatial prior | Omit CXCL12 guidance | 0.694 | 0.748 | 26.3 |
| Mixed | All guidance and crowding | 0.433 | 0.417 | 25.7 |
| Mixed | Remove chemotaxis | 0.011 | −0.002 | 21.7 |

The initial spatial-prior correlations are 0.737 and 0.786. A separate crowding diagnostic compares the local **count** of non-plasma B cells to the reference B fraction. Its correlation falls from 0.531 to 0.085 without the penalty and reaches 0.572 with the penalty. Attraction in a model without spatial exclusion allows agents to accumulate around the same field maxima. The continuous density term was added after observing this failure. These are within-section sensitivity checks. The mixed experiment retains measured stromal and expression maps. It cannot establish spontaneous follicle development, independent spatial generalization or sustained tissue homeostasis.

## Rebuild the source tables

```sh
python -m pip install -r v14/requirements.txt anndata
python v14/assemble.py --fetch
python v14/test_import.py
npm run test:human
npm run build:human
npm run audit:human
```

The build uses verified source files cached in `private/human`. By default the assembly script writes a local barcode key and analysis intermediates in the ignored `v14/results/` directory. Keep those files private. Use `--assets` and `--out` to change output directories. The Python schema tests exercise synthetic dense and sparse files, a simulated download and a mocked Census client. They do not test availability of the live service. Consult [third-party terms](THIRD_PARTY.md) and the [license](LICENSE) before redistribution.
