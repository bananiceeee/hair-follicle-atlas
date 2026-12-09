# December 1 manuscript analysis update

The November 30 scripts and generated results are retained as a traceable baseline. The final display uses 11 goat atlas labels. ORS/CP 1 contains c3, and ORS/CP 2 contains c4 and c8. The input RDS embeddings, cluster assignments and saved per-cell module scores are reused.

The cross_species directory contains membership validation, Ensembl Compara release 115 one-to-one ortholog mapping, mouse atlas module scores, paired Wald-ranked GSEA and post hoc leading-edge checks. The mouse RNA matrices and paired DESeq2 results are supplied separately. The new figure and table order is in the figure index. Figures and manuscript text are managed in the submission workspace; this directory provides analysis code.

Use the original project directory structure and the configured R 4.4.2/Seurat 5.4.0/fgsea 1.32.4 environment. Run cross_species scripts with the original project and independent output directories where requested. The historical goat comparison outputs are superseded by 01_refresh_frozen_figures.R, which reaggregates the original cell scores under the final labels. Run this plotting script with the project root and submission output root after the frozen cross-species analysis. Raw data and large RDS files are archived externally.
