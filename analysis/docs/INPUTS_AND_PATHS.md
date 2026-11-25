# External inputs and paths

## Original workspace layout

Most sources use `D:/Desktop/water` as the working root, with:

- `AROH_thesis_archive/code`, `inputs`, `results`, `figures`, `tables`;
- `01.data/public/SingleCell_Skin`: GSE182474 matrices and saved goat analysis objects;
- `01.data/internal/t2_sc_data_ref_mm39`: six mouse/mixed-species count inputs and saved RDS objects;
- `02.progress`: earlier projection and intermediate results.

To reproduce elsewhere, inspect the path assignments and `source()` calls in the selected scripts. Replace the working root consistently, including dependencies outside `AROH_thesis_archive`. Historical server scripts use `/home/...` or `/nas...` paths and require their original BAM/loom/reference inputs. These paths are filesystem locations, not credentials.

## Required input families

| Analysis | Inputs that must be supplied separately |
|---|---|
| Goat reference | Original GSE182474 matrices; saved annotated goat object for plotting-only use |
| Public gene-set derivation | Zhang et al. supplementary Table S5 (33-sample expression), S6 (DEG) and S8 (modules); goat ARS1 Ensembl release115 gene-ID/name lookup |
| Goat mapping | Annotated reference and original/frozen gene lists; scored object for plotting-only use |
| Mouse preprocessing | Six DNB count outputs, including raw/filter matrices and species-assignment information; feature naming must match the joint-reference workflow |
| Secondary comparisons | Annotated primary and hair-follicle Seurat objects, per-sample counts and recipient labels |
| Velocity | Required aligned/spliced/unspliced inputs or the saved fitted scVelo model, plus matching per-cell metadata/coordinates |
| Plots only | Saved RDS/h5ad objects and result CSVs at paths specified by each plotting file |
| Graphical-abstract tool illustration | Companion browser's published `docs/data/skin` payload from the linked atlas repository |

Final marker definitions encoded in R are included. Annotation/palette CSVs and top50/top100 membership lists are external inputs, not included in this code-only release. Raw reads, count matrices, fitted objects, full result caches, third-party supplementary workbooks and local paper PDFs are also not included.

## Upstream reference and counting

The submitted mouse experiment was counted with **dnbc4tools**, using a combined goat/mouse reference. The confirmed reference command was:

```bash
dnbc4tools rna mkref \
  --fasta GCF_001704415.2_ARS1.2_genomic.fna,GCF_000001635.27_GRCm39_genomic.fna \
  --ingtf GCF_001704415.2_ARS1.2_genomic.filter.gtf,GCF_000001635.27_GRCm39_genomic.filter2.gtf \
  --genomeDir ref_dnbc4v3_chxmm_0601 \
  --species chx1,mm39 --threads 50 --limitram 300 \
  --chrM NC_005044.2,NC_005089.1
```

The six samples used `dnbc4tools rna run` with paired cDNA FASTQs and paired oligo FASTQs, the combined reference subdirectory `chx1_and_mm39`, 40 threads and `--no_bam`. This note records confirmed upstream parameters; it does not reconstruct the unpublished GTF-filtering steps or claim that the historical Cell Ranger scripts generated the final DNB count matrices.

## Naming and version cautions

- X-1/X-2/X-3 are L1/L2/L3; M-1/M-2/M-3 are H1/H2/H3.
- Old `Unknow` values are preserved where present in the exact source snapshot; the intended display name is **Unknown**.
- Original strings and filenames may contain `program`, `Fig5`, `Fig6` or `pending`; use the final figure index to interpret current manuscript placement.
- Biological replicates are recipient mice, not individual cells. IF images derive from additional histology animals and are not extra single-cell replicates.
