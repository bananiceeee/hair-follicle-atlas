# Workflow and script entry points

The following is a map of the existing workflow, not a command to run all files sequentially. Original paths and prerequisites must be resolved first. Work on copies of input objects and outputs when reproducing an analysis.

## 1 Public goat reference

Read `code/01_public_goat_skin/00_setup_GSE182474.R`, then the numbered import, QC/clustering and annotation scripts (01, 02, 03b, 04b). Supply `inputs/manual_annotations/goat_skin_paper_final.csv` from the analysis workspace and use it for the manuscript labels. Shared helper `code/00_shared/annotation_plot_contract.R` applies the pooled ORS reporting label. The trajectory script in `归档` is historical and not part of the paper.

## 2 Public gene sets

1. `code/02_bulk_programs/01_make_fixed_gene_sets_from_TableS6_TableS8.R`: published DEG lists and WGCNA module membership, name conversion and ranking.
2. `code/02_bulk_programs/02_build_seed_gene_centered_metagenes_FINAL_checked.R`: sample-level seed correlations and metagene lists.
3. `code/03_projection/00_config.R`, shared functions, manifest builder (02), then projection runner (03): Seurat AddModuleScore mapping. Inspect how each file sources the config/helpers before invoking it.

The original workspace stores frozen top50/top100 gene lists in `inputs/projection/gene_sets`; these data files are not in this code-only release. Supply the required lists and rebuild or update the manifest. Main metagenes use the All context. Historical top30/top200/all exports and HighCHD/LowCHD robustness diagnostics are not the main seven-set comparison.

## 3 Mouse whole-skin analysis

Read `code/04_internal_mouse_T2/00_setup_T2.R` and supply the six sample matrices/species tables described in the preprocessing script. Run the needed primary stages 01–04: preprocessing, integration/clustering, marker review and annotation application. Some setup `source()` calls are commented out in original scripts, so prepare setup explicitly in a fresh R session. The required final whole-skin annotation is `inputs/manual_annotations/T2_whole_skin_paper_final.csv`.

Primary scripts 05–07 are retained earlier downstream branches. The final paired DEG/Augur/CellChat findings used in the manuscript are from the **secondary** analysis below.

## 4 Mouse hair-follicle secondary analysis

Under `code/04_internal_mouse_T2/02_HF_secondary`:

- 01 reclusters the selected hair-follicle-related cells.
- 02 applies `inputs/manual_annotations/T2_HF_secondary.csv`; follow the label-precedence logic in shared code rather than selecting a partially empty CSV field manually.
- 04 performs recipient-paired pseudobulk DESeq2 analysis. Final reported contrasts are H relative to L; significant entries use padj < 0.05 and absolute log2FC >= 0.5. Final tests require at least 10 cells in every one of the six samples for a subtype.
- 05 runs the secondary Augur analysis.
- 06 runs secondary CellChat.
- 03 (`tertiary_pending`) and 07 (`scVelo_pending`) are exploratory/placeholder sources, not final analysis entry points.

The required secondary CSV retains original source-cluster descriptions for traceability. Such provenance fields can contain earlier primary labels; apply the current primary label lookup before displaying source annotations. Do not reinterpret those historical fields as the final whole-skin classification.

## 5 RNA velocity

See `code/04_internal_mouse_T2/velocity/README.md` and its requirements files. Linux shell/Python scripts retain the original server input paths. `08_run_T2_HF_scvelo_complete_v4.py` records the model-fitting branch. `12_refresh_velocity_current_annotation.py` uses saved fitted models and current annotation/palette to refresh displays; it does not refit the model. The velocity core contains 5,645 cells, rather than all 6,026 secondary cells.

## 6 Final plotting

Use each plotting entry point in a fresh R session after its object/result dependencies exist. Consult [the figure index](FIGURE_INDEX.md). Start with `code/05_plotting/00_check_plot_inputs.R` after configuring paths. Key inputs include the annotated goat object, scored goat object, primary/secondary mouse objects, saved paired DESeq2/Augur/CellChat outputs and the velocity object. Shared annotation and plot contracts are loaded by the individual entry points. For the pooled goat ORS display, run goat plotting scripts 02, 03 and 12 in sequence. Script 03 summarizes frozen cell-level scores using the current annotation, and script 12 uses those summaries for the size comparison. For the pooled goat ORS display, run goat plotting scripts 02, 03 and 12 in sequence. Script 03 summarizes frozen cell-level scores using the current annotation, and script 12 uses those summaries for the size comparison.

The final shared marker definitions live in `code/00_shared/annotation_plot_contract.R`; the secondary palette is in `inputs/manual_annotations/T2_HF_celltype_colors.csv`. Do not change cell identities or fitted UMAPs just to regenerate display panels. Optional audit/full-marker/old assembly helpers are documented in source but are not required to recreate the selected panels.
