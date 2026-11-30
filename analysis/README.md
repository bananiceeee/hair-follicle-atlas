# Hair density analysis

Analysis and figure-generation scripts for density-associated gene sets from public goat skin transcriptomes and paired low-/high-density mouse hair follicle regeneration sites.

**Source snapshot: 30 November 2026.** This is a code-only archive of the author's working analysis. It does not contain sequencing reads, expression matrices, Seurat/scVelo objects, manuscript drafts, experimental images, or the article's final Illustrator layouts. Public derived expression data are distributed through the companion browser.

- **Gene browser:** https://bananiceeee.github.io/hair-follicle-atlas/
- **Browser source and published payloads:** https://github.com/bananiceeee/hair-follicle-atlas
- **Public goat single-cell reference:** GEO **GSE182474**.
- **Mouse sequencing accession:** BioProject **PRJNA1548797**. Submission does not imply immediate public availability; access follows the SRA release settings.

## Study and interpretation

Seven gene sets are compared in the goat skin atlas: high-CHD-up and low-CHD-up DEG sets, CHD-positive and CHD-negative WGCNA module sets, and three seed-related metagenes (ATP6V1B1, GJA1 and GPRC5D). The manuscript's main mapping uses **top50**; **top100** is the sensitivity comparison. Each final metagene is derived from **all 33 bulk samples**, including its seed. Group-specific diagnostics retained by some historical scripts are not additional main-analysis metagenes.

The mouse data contain **27,051** whole-skin cells and **6,026** cells in the secondary hair-follicle atlas. Three recipient mice each contribute paired sites. Raw labels **X/M** map to **L/H** (low/high density); the same numeric suffix denotes the same recipient. Secondary ORS B1 and ORS B2 are distinct. Goat clusters c3, c4 and c8 use the broad **ORS** reporting label. The plot marker panel uses BARX2, SOX9, KRT6A and CST6.

Augur ranks how well cell expression distinguishes density conditions. Paired pseudobulk DESeq2 tests account for recipient. These provide complementary evidence; they do not establish causality or measure the accuracy of cross-species mapping. RNA velocity and CellChat are supplementary analyses. IF provides spatial localization; it is not an L/H fluorescence-intensity comparison.

## Repository layout

| Directory | Contents |
|---|---|
| `code/00_shared` | Final marker panels, annotation application, palette and export helpers |
| `code/01_public_goat_skin` | Goat reference import, QC/clustering and annotation |
| `code/02_bulk_programs` | Published DEG/WGCNA list processing and seed-related metagenes |
| `code/03_projection` | Gene-set manifests and AddModuleScore mapping |
| `code/04_internal_mouse_T2/01_primary` | Mouse preprocessing, clustering, annotation and initial downstream analysis |
| `code/04_internal_mouse_T2/02_HF_secondary` | Hair-follicle reclustering, annotation, paired DEG, Augur and CellChat |
| `code/04_internal_mouse_T2/velocity` | spliced/unspliced preparation, saved-model review and current-annotation plots |
| `code/05_plotting` | Figure exports from existing analysis outputs |
| `code/graphical_abstract` | Optional compact web-tool illustrations from published browser data |
| `environments` | Existing R session records; velocity requirements are next to its scripts |
| `docs` | Workflow, input/path requirements, dependencies and final figure index |

**Start with [the workflow](docs/WORKFLOW.md) and [inputs and paths](docs/INPUTS_AND_PATHS.md).** See [dependencies](docs/DEPENDENCIES.md) before running. [FILE_MANIFEST.csv](FILE_MANIFEST.csv) records SHA-256 hashes for files copied from the working archive.

## Reproduction scope

Annotation CSVs, palette CSVs, gene-set membership files and projection manifests must be supplied separately; this publication contains scripts and documentation only.

The original scripts are preserved byte-for-byte. They retain author-specific Windows paths (`D:/Desktop/water/...`) and historical Linux server paths. Cloning this repository alone does not reproduce the figures: the documented external inputs and path updates are required. Some original analysis scripts source files from the original data workspace rather than this archive; those calls must be redirected to the corresponding archived source. No automatic installer or all-in-one analysis runner is provided.

Plotting entry points read existing fitted objects/results. They should not be confused with analysis entry points that recluster or refit. The final published multi-panel figures are manually assembled in Illustrator; exported intermediate panels are not a pixel-identical copy of those layouts. Figure references in older script comments and local working READMEs may precede the final Fig1–7/S1–S6 numbering; the [final figure index](docs/FIGURE_INDEX.md) takes precedence.

The `cellranger` directory is an older preprocessing branch, not the definitive DNB-based upstream pipeline. Files named `tertiary_pending`, `scVelo_pending`, archived goat trajectory scripts, optional full-marker panels and other audit helpers are retained for provenance and are **not required manuscript analyses**. Do not run every source file indiscriminately.

No analysis was rerun or altered when preparing this archive. This code release does not change the local manuscript or frozen results.
