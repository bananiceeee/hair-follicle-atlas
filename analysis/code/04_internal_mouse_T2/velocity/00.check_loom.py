#!/usr/bin/env python3

from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


# ============================================================
# 1. 路径设置
# ============================================================

PROJECT_DIR = Path(
    "/home/data2/yanghe_niu/260227sc_density2_ref_mm39/02.velo"
)

SAMPLE = "X-3"

LOOM_FILE = PROJECT_DIR / "01.loom" / f"{SAMPLE}.loom"

H5AD_FILE = (
    PROJECT_DIR
    / "02.h5ad"
    / f"{SAMPLE}_velocity_raw.h5ad"
)

QC_SUMMARY_FILE = (
    PROJECT_DIR
    / "03.qc"
    / f"{SAMPLE}_velocity_summary.tsv"
)

CELL_QC_FILE = (
    PROJECT_DIR
    / "03.qc"
    / f"{SAMPLE}_velocity_cell_qc.tsv.gz"
)

GENE_QC_FILE = (
    PROJECT_DIR
    / "03.qc"
    / f"{SAMPLE}_velocity_gene_qc.tsv.gz"
)


# ============================================================
# 2. 辅助函数
# ============================================================

def matrix_sum(matrix):
    return float(matrix.sum())


def matrix_nnz(matrix):
    if sparse.issparse(matrix):
        return int(matrix.nnz)

    return int(np.count_nonzero(matrix))


def axis_sum(matrix, axis):
    return np.asarray(
        matrix.sum(axis=axis)
    ).ravel()


def axis_nonzero(matrix, axis):
    if sparse.issparse(matrix):
        return np.asarray(
            (matrix > 0).sum(axis=axis)
        ).ravel()

    return np.count_nonzero(
        matrix,
        axis=axis
    )


# ============================================================
# 3. 读取 loom
# ============================================================

print(f"Reading: {LOOM_FILE}")

adata = sc.read_loom(
    LOOM_FILE,
    sparse=True,
    cleanup=False,
    X_name="spliced",
    obs_names="CellID",
    var_names="Gene"
)

print("\nAnnData object:")
print(adata)

print("\nLayers:")
print(list(adata.layers.keys()))

print("\nFirst five cell IDs:")
print(adata.obs_names[:5].tolist())

print("\nFirst five genes:")
print(adata.var_names[:5].tolist())


# ============================================================
# 4. 检查 velocity layers
# ============================================================

required_layers = [
    "spliced",
    "unspliced",
    "ambiguous"
]

missing_layers = [
    layer
    for layer in required_layers
    if layer not in adata.layers
]

if missing_layers:
    raise ValueError(
        "Missing velocity layers: "
        + ", ".join(missing_layers)
    )


# ============================================================
# 5. 检查重复细胞名和基因名
# ============================================================

duplicated_cells = int(
    adata.obs_names.duplicated().sum()
)

duplicated_genes = int(
    adata.var_names.duplicated().sum()
)

print(
    "\nDuplicated cell IDs:",
    duplicated_cells
)

print(
    "Duplicated gene names:",
    duplicated_genes
)

adata.obs_names_make_unique()
adata.var_names_make_unique()


# ============================================================
# 6. 计算整体计数
# ============================================================

layer_totals = {}
layer_nnz = {}

for layer in required_layers:
    matrix = adata.layers[layer]

    layer_totals[layer] = matrix_sum(matrix)
    layer_nnz[layer] = matrix_nnz(matrix)

all_counts = sum(
    layer_totals.values()
)

if all_counts == 0:
    raise ValueError(
        "All velocity layers contain zero counts."
    )

layer_fractions = {
    layer: layer_totals[layer] / all_counts
    for layer in required_layers
}

print("\nGlobal velocity counts:")

for layer in required_layers:
    print(
        f"{layer}: "
        f"total={layer_totals[layer]:,.0f}, "
        f"nnz={layer_nnz[layer]:,}, "
        f"fraction={layer_fractions[layer]:.4f}"
    )


# ============================================================
# 7. 细胞水平统计
# ============================================================

cell_qc = pd.DataFrame(
    index=adata.obs_names
)

for layer in required_layers:
    cell_qc[f"{layer}_counts"] = axis_sum(
        adata.layers[layer],
        axis=1
    )

    cell_qc[f"{layer}_genes"] = axis_nonzero(
        adata.layers[layer],
        axis=1
    )

cell_qc["velocity_total_counts"] = (
    cell_qc["spliced_counts"]
    + cell_qc["unspliced_counts"]
    + cell_qc["ambiguous_counts"]
)

denominator = (
    cell_qc["velocity_total_counts"]
    .replace(0, np.nan)
)

cell_qc["spliced_fraction"] = (
    cell_qc["spliced_counts"]
    / denominator
)

cell_qc["unspliced_fraction"] = (
    cell_qc["unspliced_counts"]
    / denominator
)

cell_qc["ambiguous_fraction"] = (
    cell_qc["ambiguous_counts"]
    / denominator
)

cell_qc.index.name = "cell_id"

cell_qc.to_csv(
    CELL_QC_FILE,
    sep="\t",
    compression="gzip"
)


# ============================================================
# 8. 基因水平统计
# ============================================================

gene_qc = pd.DataFrame(
    index=adata.var_names
)

for layer in required_layers:
    gene_qc[f"{layer}_counts"] = axis_sum(
        adata.layers[layer],
        axis=0
    )

    gene_qc[f"{layer}_cells"] = axis_nonzero(
        adata.layers[layer],
        axis=0
    )

gene_qc["velocity_total_counts"] = (
    gene_qc["spliced_counts"]
    + gene_qc["unspliced_counts"]
    + gene_qc["ambiguous_counts"]
)

gene_qc.index.name = "gene"

gene_qc.to_csv(
    GENE_QC_FILE,
    sep="\t",
    compression="gzip"
)


# ============================================================
# 9. 将统计信息加入 AnnData
# ============================================================

for column in cell_qc.columns:
    adata.obs[column] = cell_qc[
        column
    ].to_numpy()

for column in gene_qc.columns:
    adata.var[column] = gene_qc[
        column
    ].to_numpy()


# ============================================================
# 10. 汇总表
# ============================================================

summary = pd.DataFrame(
    {
        "metric": [
            "sample",
            "n_cells",
            "n_genes",
            "duplicated_cells_before_make_unique",
            "duplicated_genes_before_make_unique",
            "spliced_total",
            "unspliced_total",
            "ambiguous_total",
            "spliced_fraction",
            "unspliced_fraction",
            "ambiguous_fraction",
            "median_spliced_counts_per_cell",
            "median_unspliced_counts_per_cell",
            "median_ambiguous_counts_per_cell",
            "median_spliced_genes_per_cell",
            "median_unspliced_genes_per_cell",
            "cells_with_spliced",
            "cells_with_unspliced",
            "genes_with_spliced",
            "genes_with_unspliced"
        ],
        "value": [
            SAMPLE,
            adata.n_obs,
            adata.n_vars,
            duplicated_cells,
            duplicated_genes,
            int(layer_totals["spliced"]),
            int(layer_totals["unspliced"]),
            int(layer_totals["ambiguous"]),
            layer_fractions["spliced"],
            layer_fractions["unspliced"],
            layer_fractions["ambiguous"],
            float(
                cell_qc[
                    "spliced_counts"
                ].median()
            ),
            float(
                cell_qc[
                    "unspliced_counts"
                ].median()
            ),
            float(
                cell_qc[
                    "ambiguous_counts"
                ].median()
            ),
            float(
                cell_qc[
                    "spliced_genes"
                ].median()
            ),
            float(
                cell_qc[
                    "unspliced_genes"
                ].median()
            ),
            int(
                (
                    cell_qc[
                        "spliced_counts"
                    ] > 0
                ).sum()
            ),
            int(
                (
                    cell_qc[
                        "unspliced_counts"
                    ] > 0
                ).sum()
            ),
            int(
                (
                    gene_qc[
                        "spliced_counts"
                    ] > 0
                ).sum()
            ),
            int(
                (
                    gene_qc[
                        "unspliced_counts"
                    ] > 0
                ).sum()
            )
        ]
    }
)

summary.to_csv(
    QC_SUMMARY_FILE,
    sep="\t",
    index=False
)

print("\nVelocity summary:")
print(
    summary.to_string(
        index=False
    )
)


# ============================================================
# 11. 保存 h5ad
# ============================================================

adata.write_h5ad(
    H5AD_FILE,
    compression="gzip"
)

print(
    f"\nSaved H5AD:\n{H5AD_FILE}"
)

print(
    f"\nSaved summary:\n{QC_SUMMARY_FILE}"
)

print(
    f"\nSaved cell QC:\n{CELL_QC_FILE}"
)

print(
    f"\nSaved gene QC:\n{GENE_QC_FILE}"
)

print("\nCompleted.")
