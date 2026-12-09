# Hair Follicle Regeneration Atlas

A static gene expression browser for paired low- and high-density mouse hair follicle regeneration sites. Search an official mouse gene symbol and switch between whole skin and the hair follicle subset. The L/H view uses the same expression scale for both groups.

The viewer uses saved UMAP coordinates and final annotations. RNA counts are normalized to 10,000 counts per cell and log1p-transformed. For distribution, expression is rounded to the nearest 1/4096 of a log-normalized unit, and coordinates are stored as 32-bit floats. The display caps each gene's color scale at the 99th percentile of positive values in the selected atlas.

## Local preview

Serve the published directory using any static HTTP server. For example, run `python -m http.server 8765 --directory docs` and open `http://localhost:8765`. The browser needs native gzip decompression support.

## Data format

Each atlas has a gene index, cell type palette, anonymous UMAP coordinates with cell-type and L/H codes, and gzip-compressed expression shards of up to 24 genes. Only the selected gene's shard is fetched. The source RDS objects and raw sequencing files are separate from this repository.

`tools/export.R` exports the two frozen analysis objects and verifies annotation counts against the figure source tables. Run `node tools/verify.mjs` to check the published payloads.

## Goat gene-set membership

The membership lookup uses the seven frozen goat top-50 sets and Ensembl Compara release 115 one-to-one mouse orthologs. The goat-skin match flag describes availability of the goat gene in the goat expression reference. Rebuild the source membership file with `python tools/export_gene_sets.py PATH_TO_FIG1_SOURCE_DATA`, then run `python tools/export_ortholog_sets.py PATH_TO_GENE_SET_MEMBER_ORTHOLOGY.csv`.

## Manuscript analysis code

The [analysis archive](analysis/README.md) contains manuscript scripts and input instructions. The [December 1 analysis update](analysis/final_submission_20261201/README.md) records the final goat labels and the cross-species scripts. The browser expression bundles in `docs/` contain the two mouse atlases.
