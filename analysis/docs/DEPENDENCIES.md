# Dependency inventory

This inventory is extracted from source imports. It includes optional/legacy scripts, standard libraries and project-local modules; it is **not** a package installation list or a tested universal environment lock. Dependencies differ by stage.

## R imports and namespaces

`Augur`, `CellChat`, `DESeq2`, `Matrix`, `RColorBrewer`, `SCP`, `Seurat`, `SeuratObject`, `SingleCellExperiment`, `SoupX`, `SummarizedExperiment`, `VennDiagram`, `data.table`, `dplyr`, `forcats`, `future`, `ggplot2`, `ggrastr`, `ggrepel`, `ggsci`, `grDevices`, `grid`, `gtable`, `harmony`, `igraph`, `methods`, `mgcv`, `monocle3`, `parallel`, `patchwork`, `presto`, `purrr`, `ragg`, `readr`, `readxl`, `scDblFinder`, `scales`, `stats`, `stringr`, `tibble`, `tidyr`, `tidyselect`, `tools`, `utils`

## Python imports

`PIL`, `__future__`, `anndata`, `argparse`, `base64`, `collections`, `copy`, `csv`, `datetime`, `gzip`, `hashlib`, `importlib`, `io`, `json`, `math`, `matplotlib`, `numpy`, `os`, `pandas`, `pathlib`, `platform`, `pypdf`, `re`, `reportlab`, `scanpy`, `scipy`, `scvelo`, `shutil`, `struct`, `subprocess`, `sys`, `tarfile`, `traceback`, `typing`, `xml`

## Existing version records

- `environments/Augur_sessionInfo.txt` and `CellChat_sessionInfo.txt` record their actual saved R sessions.
- `code/04_internal_mouse_T2/velocity/requirements_velocity_plot.txt` describes plotting dependencies; the adjacent `.lock.txt` is the recorded plotting environment.
- Linux velocity fitting, DNB counting, R analyses and publication graphics are separate environments. No blanket package-version pinning has been invented for stages lacking a saved session record.
- Some plots require Arial or other local fonts. Illustrator layout and font editing are outside the computational pipeline.
