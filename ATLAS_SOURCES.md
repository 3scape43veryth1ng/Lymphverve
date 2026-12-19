# Choosing a lymph node reference

Lymphverve was created by Hyeonjun Jeon (KAIST).

The default **human** workspace uses the Tabula Sapiens v1 author roster, V1 Human Lymph Node spatial summaries, pooled lymphoid profiles and CELLxGENE Census derivatives. See [the human data ledger](HUMAN.md). The separate mouse model retains its own empirical scales and inputs.

## Mouse model inputs

| Source | Material used | Boundaries |
| --- | --- | --- |
| [GSE173778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173778) via [SpatialDDLSdata](https://github.com/diegommcc/SpatialDDLSdata/tree/9e60e67ccb42da479d274b57d60563f5c8301447/data) | Mouse draining lymph node single-cell counts and Visium. Of 7,235 PBS singlets, batch 2 supplies 4,043 annotated reference profiles across seven types. Batch 3 is withheld. One PBS section supplies 369 spots. | The baseline pool contains mature B, CD4, CD8, cDC1, cDC2, migratory DC and macrophage profiles. MS batch 0 contributes only to building the diffusion map, alongside batch 2. MS batch 1 is held out. The MS contrasts and two MS sections are exploratory comparisons. There is no matched 3D position, age or trajectory for each barcode. |
| [Rodda et al.](https://doi.org/10.1016/j.immuni.2018.04.006), [GSE112903](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112903) | Nine summarized mouse stromal profiles from the [published reference](https://github.com/rnabioco/antigen-tracking/tree/ecf998a923d455a1fcb25464415a3b78230885c8/ref) | Expression priors cannot reconstruct a particular FRC mesh. |
| [Sheridan et al.](https://doi.org/10.5281/zenodo.15871881), [Xenium metadata](https://github.com/rnabioco/antigen-exchange/tree/99d011c2ab14ce24282083ee42f07ab529456a68/results/geo) | T and B distances to the nearest annotated lymphatic endothelial cell in 11 mouse regions after immunization | A two-dimensional distance to a cell center cannot validate time to reach the wall of a patent sinus. |

See [pinned input hashes](atlas/provenance.json), [reference rights](THIRD_PARTY.md) and [the simulation methods](MULTISCALE.md).

## Additional mouse references

* [Tabula Muris Senis](https://doi.org/10.1038/s41586-020-2496-1) is a multi-organ aging resource. The 36 rows for this collection in the catalog snapshot below include marrow, spleen and thymus. None lists lymph node as an explicit tissue. Mesenteric fat is not a mesenteric node.
* [ImmGen](https://www.immgen.org/) is useful for defined immune populations and stromal reference markers. Compare the cell sorting gates and modality before applying such a prior.
* [GSE172526](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172526) and [Pezoldt et al.](https://github.com/jpezoldt/LymphNode_StromaCell_Ontogeny) provide a separate stromal ontogeny reference. It could test the assumed initial stromal state across developmental stages.
* The CELLxGENE collection *Immune microniches shape intestinal Treg function* includes mesenteric lymph nodes. Its Global dataset ID is `db83a61c-64d9-4266-bfcb-3d1469e42824`. Subset on tissue first. Pooling it with peripheral nodes could conflate regional differences with cell states.

## Human resources by use

| Question | Human reference | Sampling implications |
| --- | --- | --- |
| How do cells differ between organs? | [Domínguez Conde et al.](https://doi.org/10.1126/science.abl5197), [CELLxGENE collection](https://cellxgene.cziscience.com/collections/62ef75e4-cbea-454e-a0ce-998ec40223d3) | The Global dataset includes thoracic and mesenteric lymph nodes, blood, spleen, marrow and thymus. It lists 329,762 cells across tissues in the catalog snapshot. These are cross-sectional samples. |
| What does an anatomically defined human LN contain? | [Tabula Sapiens](https://doi.org/10.1126/science.abl4896), [collection](https://cellxgene.cziscience.com/collections/e5f58829-1a66-40b5-a624-9046778e74f5), dataset `18eb630b-a754-4111-8cd4-c24ec80aa5ec` | The catalog groups 53,275 records under an inguinal label. The authors' per-record anatomical positions identify 8,683 inguinal, 4,700 supradiaphragmatic and 39,892 unspecified observations. Use the per-record field for site analysis. These are sampled cells across three donors. |
| How should regions and cell types be named? | [HuBMAP Human Reference Atlas lymph node ASCT+B](https://doi.org/10.48539/HBM437.JQVC.953) and [ontology checks](https://github.com/hubmapconsortium/ccf-validation-tools/blob/4795c29e5261fb304f2b518de731535bcbf3dbeb/docs/Lymph_node/README.md) | Harmonize the subcapsular sinus, primary follicles, interfollicular cortex, light zone, HEV, cell types and markers. Structure names do not provide donor-level expression or dynamics. |
| Where are the transcripts? | [Human lymph node Visium](https://www.10xgenomics.com/datasets/human-lymph-node-1-standard-1-0-0) and [Xenium Prime preview](https://www.10xgenomics.com/datasets/preview-data-xenium-prime-gene-expression) | Visium provides capture spots. Xenium Prime includes a reactive FFPE lymph node. Keep the reactive sample separate from resting controls. |
| What stromal states vary with inflammation? | [Human LN FRC analysis](https://github.com/mluetge/humanLN24) with [E-MTAB-13857](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13857) and [E-MTAB-13861](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13861) | Check sampling and inflammation before transferring a stromal label. |

The catalog information is cross-checked using two public snapshots, [dataset and tissue names](https://github.com/Genentech/SpatialAgent/blob/521ea0374451875db1697d4ade8f4479244d1ee4/data/czi_census_datasets_v4_short.csv) and [dataset counts and collections](https://github.com/cns-iu/hra-literature/blob/ac2196a34e7ae62eb4d7062eb35101db2660519c/data/experimental/cxg_datasets.csv). These snapshots may differ from the live portal. Subsets overlap broader collections. Do not sum their counts. These lists cannot rank the species by the number of available spatial sections.

## Cross-species comparison

Keep species, node drainage site, age, donor, exposure, collection time, section ID, platform and the original annotation on every observation. Align curated cell types before mapping unambiguous orthologs. Retain species-specific labels for unmapped genes. Fit the supply, size, vessel geometry, traffic and signaling models separately and reserve entire donors and sections for testing. Compare dimensionless outputs such as within-node cell fractions and enrichment relative to local stroma. Only compare an absolute distance or a rate after matching measurement definitions. A 3D flow field, lineage tracing and receptor kinetics need independent measurements.
