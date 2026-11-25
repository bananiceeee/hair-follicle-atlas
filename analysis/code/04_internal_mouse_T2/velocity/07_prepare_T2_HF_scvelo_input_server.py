#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from __future__ import annotations

import re
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


#### 00. 路径与参数 ####

PROJECT_DIR = Path(
    "/home/data2/yanghe_niu/260227sc_density2_ref_mm39/02.velo"
)

H5AD_DIR = PROJECT_DIR / "02.h5ad"
SEURAT_INFO_DIR = PROJECT_DIR / "04.seurat_info" / "HF"
QC_DIR = PROJECT_DIR / "03.qc"
OUT_DIR = PROJECT_DIR / "04.seurat_merge"

META_TSV = SEURAT_INFO_DIR / "T2_HF_scvelo_metadata.tsv"
UMAP_TSV = SEURAT_INFO_DIR / "T2_HF_scvelo_hf_umap.tsv"

SAMPLES = ["M-1", "M-2", "M-3", "X-1", "X-2", "X-3"]

# 输入RDS已经是毛囊相关二次注释子集，不再额外筛选一级细胞类型。
ANNOTATION_COLUMN = "hf_subtype_label"
TARGET_ANNOTATIONS: list[str] = []

OUTPUT_H5AD = (
    OUT_DIR / "T2_HF_velocity_subannotated_raw.h5ad"
)

MATCH_TSV = QC_DIR / "T2_HF_velocity_match_summary.tsv"
QC_TSV = QC_DIR / "T2_HF_velocity_summary.tsv"
CELL_QC = QC_DIR / "T2_HF_velocity_cell_qc.tsv.gz"
GENE_QC = QC_DIR / "T2_HF_velocity_gene_qc.tsv.gz"
ANNOTATION_COUNTS = QC_DIR / "T2_HF_velocity_annotation_counts.tsv"

LAYERS = ("spliced", "unspliced", "ambiguous")


#### 01. 通用函数 ####

def fail(message: str) -> None:
    raise RuntimeError(message)


def is_mouse_gene(name: str) -> bool:
    return re.match(r"^(mm39|mm10)[-_]", str(name), re.I) is not None


def clean_mouse_gene(name: str) -> str:
    value = re.sub(
        r"^(mm39|mm10)[-_]",
        "",
        str(name),
        count=1,
        flags=re.I,
    )
    return value.replace("_", "-")


def prepare_mouse_genes(
    x: ad.AnnData,
    sample: str,
) -> ad.AnnData:
    keep = np.array(
        [is_mouse_gene(gene) for gene in x.var_names],
        dtype=bool,
    )

    if keep.sum() == 0:
        fail(
            f"{sample}：未识别到带 mm39/mm10 前缀的小鼠基因。"
        )

    x = x[:, keep].copy()

    new_names = pd.Index(
        [clean_mouse_gene(gene) for gene in x.var_names]
    )

    if new_names.duplicated().any():
        duplicated = (
            new_names[new_names.duplicated()]
            .unique()
            .tolist()
        )
        fail(
            f"{sample}：去除物种前缀后出现重复基因。"
            f"示例：{duplicated[:20]}"
        )

    x.var["velocity_original_gene_id"] = (
        x.var_names.astype(str)
    )
    x.var_names = new_names

    return x


def canonical(value: str) -> str:
    return re.sub(
        r"[^A-Za-z0-9]",
        "",
        str(value),
    ).upper()


def sample_variants(sample: str) -> set[str]:
    return {
        sample,
        sample.replace("-", "_"),
        sample.replace("-", ""),
    }


def velocity_barcode(
    cell_id: str,
    sample: str,
) -> str:
    """
    将 velocity h5ad 的细胞名标准化为不含样本前缀和末尾 x 的主体 ID。

    示例：
    M-1:CELL10269_N2x -> CELL10269_N2
    X-1:CELL123_N4x   -> CELL123_N4

    Seurat 末尾的 _1、_2、... 不在这里硬编码，
    而是在每个 sample_id 内部根据 metadata 自动匹配。
    """
    value = str(cell_id).strip()

    for prefix in sorted(
        sample_variants(sample),
        key=len,
        reverse=True,
    ):
        value = re.sub(
            rf"^{re.escape(prefix)}x?[:_-]",
            "",
            value,
            count=1,
            flags=re.I,
        )

    value = re.sub(
        r"x$",
        "",
        value,
        count=1,
        flags=re.I,
    )

    return value


def seurat_candidates(
    cell_id: str,
    sample: str,
) -> list[str]:
    """
    为 Seurat cell ID 生成样本内匹配候选。

    示例：
    CELL10269_N2_1
    -> CELL10269_N2_1
    -> CELL10269_N2

    由于匹配是在单个 sample_id 的 metadata 子集中进行，
    可以安全地去掉末尾的数字后缀用于匹配 velocity 主体 ID。
    若同一样本内出现歧义，后续 unique_map 会自动排除该键。
    """
    original = str(cell_id).strip()
    values = [original]

    for token in sample_variants(sample):
        values.append(
            re.sub(
                rf"^{re.escape(token)}x?[:_-]",
                "",
                original,
                count=1,
                flags=re.I,
            )
        )

    expanded = list(values)

    for value in values:
        expanded.append(
            re.sub(
                r"_[0-9]+$",
                "",
                value,
                count=1,
            )
        )

    return list(
        dict.fromkeys(
            value
            for value in expanded
            if value
        )
    )



#### 02. 数据读取与检查 ####

def read_seurat_exports() -> tuple[pd.DataFrame, pd.DataFrame]:
    if not META_TSV.is_file():
        fail(f"缺少 metadata 文件：{META_TSV}")

    if not UMAP_TSV.is_file():
        fail(f"缺少 UMAP 文件：{UMAP_TSV}")

    meta = pd.read_csv(
        META_TSV,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    umap = pd.read_csv(
        UMAP_TSV,
        sep="\t",
        dtype={
            "seurat_cell_id": str,
            "HFUMAP_1": float,
            "HFUMAP_2": float,
        },
    )

    required_meta_columns = {
        "seurat_cell_id",
        "sample_id",
        "condition",
        "replicate",
        ANNOTATION_COLUMN,
    }

    missing_meta_columns = sorted(
        required_meta_columns - set(meta.columns)
    )

    if missing_meta_columns:
        fail(
            "metadata 缺少列："
            + ", ".join(missing_meta_columns)
        )

    required_umap_columns = {
        "seurat_cell_id",
        "HFUMAP_1",
        "HFUMAP_2",
    }

    missing_umap_columns = sorted(
        required_umap_columns - set(umap.columns)
    )

    if missing_umap_columns:
        fail(
            "UMAP 文件缺少列："
            + ", ".join(missing_umap_columns)
        )

    if meta["seurat_cell_id"].duplicated().any():
        fail("metadata 中 seurat_cell_id 不唯一。")

    if umap["seurat_cell_id"].duplicated().any():
        fail("UMAP 中 seurat_cell_id 不唯一。")

    meta = meta.set_index("seurat_cell_id")
    umap = umap.set_index("seurat_cell_id")

    missing_umap_ids = meta.index.difference(umap.index)
    extra_umap_ids = umap.index.difference(meta.index)

    print("Seurat 导出文件检查：")
    print(f"  metadata cells: {meta.shape[0]}")
    print(f"  UMAP cells: {umap.shape[0]}")
    print(
        "  metadata cells missing UMAP: "
        f"{len(missing_umap_ids)}"
    )
    print(
        "  UMAP cells missing metadata: "
        f"{len(extra_umap_ids)}"
    )

    if len(missing_umap_ids) > 0:
        fail(
            "有最终 metadata 细胞缺少 UMAP。示例："
            + ", ".join(
                missing_umap_ids[:10].astype(str)
            )
        )

    # 严格按 metadata 顺序排列 UMAP
    umap = umap.loc[meta.index].copy()

    if not meta.index.equals(umap.index):
        fail("metadata 与 UMAP 细胞顺序无法统一。")

    if not np.isfinite(
        umap[["HFUMAP_1", "HFUMAP_2"]].to_numpy()
    ).all():
        fail("UMAP 坐标中存在 NA、Inf 或非有限值。")

    annotation_missing = (
        meta[ANNOTATION_COLUMN]
        .astype(str)
        .str.strip()
        .eq("")
        .sum()
    )

    print(
        f"  {ANNOTATION_COLUMN} 空值细胞: "
        f"{annotation_missing}"
    )

    if TARGET_ANNOTATIONS:
        available = set(
            meta[ANNOTATION_COLUMN].astype(str)
        )
        missing_annotations = sorted(
            set(TARGET_ANNOTATIONS) - available
        )

        if missing_annotations:
            fail(
                "metadata 中不存在这些注释："
                + ", ".join(missing_annotations)
            )

        meta = meta.loc[
            meta[ANNOTATION_COLUMN].isin(
                TARGET_ANNOTATIONS
            )
        ].copy()

        umap = umap.loc[meta.index].copy()

    return meta, umap


#### 03. 细胞匹配 ####

def match_sample(
    x: ad.AnnData,
    meta: pd.DataFrame,
    sample: str,
) -> tuple[ad.AnnData, dict]:
    meta_s = meta.loc[
        meta["sample_id"].astype(str) == sample
    ].copy()

    if meta_s.empty:
        fail(
            f"Seurat metadata 中没有样本 {sample}"
        )

    key_hits: dict[str, list[str]] = {}

    for seurat_id in meta_s.index:
        for candidate in seurat_candidates(
            seurat_id,
            sample,
        ):
            key = canonical(candidate)
            key_hits.setdefault(key, []).append(
                seurat_id
            )

    unique_map: dict[str, str] = {}

    for key, ids in key_hits.items():
        unique_ids = list(dict.fromkeys(ids))

        if len(unique_ids) == 1:
            unique_map[key] = unique_ids[0]

    matched_ids = [
        unique_map.get(
            canonical(
                velocity_barcode(cell_id, sample)
            )
        )
        for cell_id in x.obs_names
    ]

    keep = np.array(
        [
            matched_id is not None
            for matched_id in matched_ids
        ],
        dtype=bool,
    )

    retained_ids = [
        matched_id
        for matched_id in matched_ids
        if matched_id is not None
    ]

    y = x[keep].copy()

    y.obs["velocity_cell_id"] = (
        y.obs_names.astype(str)
    )

    y.obs_names = pd.Index(retained_ids)

    if not y.obs_names.is_unique:
        fail(
            f"{sample}：匹配后 Seurat cell ID 不唯一。"
        )

    meta_aligned = meta_s.loc[y.obs_names]

    for column in meta_aligned.columns:
        y.obs[column] = (
            meta_aligned[column]
            .astype(str)
            .to_numpy()
        )

    y.obs["velocity_annotation"] = (
        y.obs[ANNOTATION_COLUMN]
        .astype(str)
        .to_numpy()
    )

    stats = {
        "sample_id": sample,
        "n_velocity_raw": x.n_obs,
        "n_seurat_target": meta_s.shape[0],
        "n_matched": y.n_obs,
        "velocity_match_rate": (
            y.n_obs / x.n_obs
            if x.n_obs > 0
            else np.nan
        ),
        "seurat_recovery_rate": (
            y.n_obs / meta_s.shape[0]
            if meta_s.shape[0] > 0
            else np.nan
        ),
    }

    return y, stats


#### 04. Velocity QC ####

def axis_sum(
    matrix,
    axis: int,
) -> np.ndarray:
    return np.asarray(
        matrix.sum(axis=axis)
    ).ravel()


def axis_nnz(
    matrix,
    axis: int,
) -> np.ndarray:
    if sparse.issparse(matrix):
        return np.asarray(
            (matrix > 0).sum(axis=axis)
        ).ravel()

    return np.count_nonzero(
        matrix,
        axis=axis,
    )


def velocity_qc(
    x: ad.AnnData,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    missing_layers = [
        layer
        for layer in LAYERS
        if layer not in x.layers
    ]

    if missing_layers:
        fail(
            "AnnData 缺少 layers："
            + ", ".join(missing_layers)
        )

    spliced = x.layers["spliced"]
    unspliced = x.layers["unspliced"]
    ambiguous = x.layers["ambiguous"]

    cell = x.obs.copy()

    cell["spliced_counts"] = axis_sum(
        spliced,
        axis=1,
    )
    cell["unspliced_counts"] = axis_sum(
        unspliced,
        axis=1,
    )
    cell["ambiguous_counts"] = axis_sum(
        ambiguous,
        axis=1,
    )

    cell["spliced_genes"] = axis_nnz(
        spliced,
        axis=1,
    )
    cell["unspliced_genes"] = axis_nnz(
        unspliced,
        axis=1,
    )
    cell["ambiguous_genes"] = axis_nnz(
        ambiguous,
        axis=1,
    )

    total_cell = (
        cell["spliced_counts"]
        + cell["unspliced_counts"]
        + cell["ambiguous_counts"]
    ).replace(0, np.nan)

    cell["spliced_fraction"] = (
        cell["spliced_counts"] / total_cell
    )
    cell["unspliced_fraction"] = (
        cell["unspliced_counts"] / total_cell
    )
    cell["ambiguous_fraction"] = (
        cell["ambiguous_counts"] / total_cell
    )

    gene = x.var.copy()

    gene["spliced_counts"] = axis_sum(
        spliced,
        axis=0,
    )
    gene["unspliced_counts"] = axis_sum(
        unspliced,
        axis=0,
    )
    gene["ambiguous_counts"] = axis_sum(
        ambiguous,
        axis=0,
    )

    gene["cells_with_spliced"] = axis_nnz(
        spliced,
        axis=0,
    )
    gene["cells_with_unspliced"] = axis_nnz(
        unspliced,
        axis=0,
    )
    gene["cells_with_ambiguous"] = axis_nnz(
        ambiguous,
        axis=0,
    )

    spliced_total = float(spliced.sum())
    unspliced_total = float(unspliced.sum())
    ambiguous_total = float(ambiguous.sum())

    total = (
        spliced_total
        + unspliced_total
        + ambiguous_total
    )

    summary = {
        "n_cells": x.n_obs,
        "n_genes": x.n_vars,
        "spliced_total": spliced_total,
        "unspliced_total": unspliced_total,
        "ambiguous_total": ambiguous_total,
        "spliced_fraction": (
            spliced_total / total
            if total > 0
            else np.nan
        ),
        "unspliced_fraction": (
            unspliced_total / total
            if total > 0
            else np.nan
        ),
        "ambiguous_fraction": (
            ambiguous_total / total
            if total > 0
            else np.nan
        ),
        "median_spliced_counts_per_cell": (
            np.median(cell["spliced_counts"])
        ),
        "median_unspliced_counts_per_cell": (
            np.median(cell["unspliced_counts"])
        ),
        "median_spliced_genes_per_cell": (
            np.median(cell["spliced_genes"])
        ),
        "median_unspliced_genes_per_cell": (
            np.median(cell["unspliced_genes"])
        ),
        "cells_with_unspliced": int(
            (cell["unspliced_counts"] > 0).sum()
        ),
        "genes_with_unspliced": int(
            (gene["unspliced_counts"] > 0).sum()
        ),
    }

    return cell, gene, summary


#### 05. 主程序 ####

def main() -> None:
    QC_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    OUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    print("Python 环境：")
    print(f"  executable: {sys.executable}")
    print(f"  scanpy: {version('scanpy')}")
    print(f"  anndata: {version('anndata')}")
    print(f"  numpy: {np.__version__}")
    print(f"  pandas: {pd.__version__}")

    for sample in SAMPLES:
        path = (
            H5AD_DIR
            / f"{sample}_velocity_raw.h5ad"
        )

        if not path.is_file():
            fail(f"缺少 velocity h5ad：{path}")

    print("\n[1/5] 读取04c毛囊子集导出的metadata与hf_umap")
    meta, umap = read_seurat_exports()

    annotation_counts = (
        meta[ANNOTATION_COLUMN]
        .astype(str)
        .value_counts(dropna=False)
        .rename_axis(ANNOTATION_COLUMN)
        .reset_index(name="n_cells")
    )

    annotation_counts.to_csv(
        ANNOTATION_COUNTS,
        sep="\t",
        index=False,
    )

    adatas: list[ad.AnnData] = []
    match_rows: list[dict] = []
    per_sample_qc: list[dict] = []

    print("\n[2/5] 逐样本匹配 velocity 与 Seurat 细胞")

    for sample in SAMPLES:
        path = (
            H5AD_DIR
            / f"{sample}_velocity_raw.h5ad"
        )

        print(f"\n  {sample}: {path}")

        x = sc.read_h5ad(path)

        raw_n_cells = x.n_obs
        raw_n_genes = x.n_vars

        x = prepare_mouse_genes(
            x,
            sample,
        )

        mouse_n_genes = x.n_vars

        x, match_stats = match_sample(
            x,
            meta,
            sample,
        )

        if x.n_obs == 0:
            velocity_examples = [
                velocity_barcode(cell_id, sample)
                for cell_id in x.obs_names[:10]
            ]

            seurat_examples = [
                re.sub(
                    r"_[0-9]+$",
                    "",
                    str(cell_id),
                )
                for cell_id in meta.loc[
                    meta["sample_id"].astype(str) == sample
                ].index[:10]
            ]

            fail(
                f"{sample}：与 Seurat 匹配到 0 个细胞。"
                f" velocity 标准化示例：{velocity_examples}；"
                f" Seurat 标准化示例：{seurat_examples}"
            )

        missing_umap = (
            x.obs_names
            .difference(umap.index)
        )

        if len(missing_umap) > 0:
            fail(
                f"{sample}：匹配细胞中有 "
                f"{len(missing_umap)} 个缺少 UMAP。"
            )

        x.obsm["X_umap"] = umap.loc[
            x.obs_names,
            ["HFUMAP_1", "HFUMAP_2"],
        ].to_numpy(dtype=float)

        x.uns["velocity_umap_source"] = "Seurat hf_umap"

        x.obs["seurat_cell_id"] = (
            x.obs_names.astype(str)
        )

        x.obs["velocity_global_id"] = [
            f"{sample}:{cell_id}"
            for cell_id in x.obs_names
        ]

        x.obs_names = pd.Index(
            x.obs["velocity_global_id"]
        )

        _, _, sample_qc = velocity_qc(x)

        sample_qc.update(match_stats)
        sample_qc["n_velocity_genes_raw"] = (
            raw_n_genes
        )
        sample_qc["n_mouse_genes"] = (
            mouse_n_genes
        )

        per_sample_qc.append(sample_qc)
        match_rows.append(match_stats)
        adatas.append(x)

        print(
            f"    velocity raw cells = {raw_n_cells}"
        )
        print(
            f"    Seurat target cells = "
            f"{match_stats['n_seurat_target']}"
        )
        print(
            f"    matched cells = {x.n_obs}"
        )
        print(
            f"    Seurat recovery rate = "
            f"{match_stats['seurat_recovery_rate']:.4f}"
        )
        print(
            f"    mouse genes = {mouse_n_genes}"
        )

    pd.DataFrame(match_rows).to_csv(
        MATCH_TSV,
        sep="\t",
        index=False,
    )

    print("\n[3/5] 合并六个样本的毛囊子集细胞")

    combined = ad.concat(
        adatas,
        axis=0,
        join="inner",
        merge="same",
        uns_merge="same",
        index_unique=None,
    )

    if not combined.obs_names.is_unique:
        fail("合并后细胞名不唯一。")

    combined.X = (
        combined.layers["spliced"].copy()
    )

    print(
        f"  combined = {combined.n_obs} cells × "
        f"{combined.n_vars} common mouse genes"
    )

    print("\n[4/5] 计算毛囊子集velocity QC")

    cell_qc, gene_qc, total_qc = (
        velocity_qc(combined)
    )

    total_velocity_raw = sum(
        row["n_velocity_raw"]
        for row in match_rows
    )

    total_qc.update(
        {
            "sample_id": "ALL",
            "n_velocity_raw": total_velocity_raw,
            "n_seurat_target": meta.shape[0],
            "n_matched": combined.n_obs,
            "velocity_match_rate": (
                combined.n_obs / total_velocity_raw
                if total_velocity_raw > 0
                else np.nan
            ),
            "seurat_recovery_rate": (
                combined.n_obs / meta.shape[0]
                if meta.shape[0] > 0
                else np.nan
            ),
            "n_velocity_genes_raw": np.nan,
            "n_mouse_genes": combined.n_vars,
        }
    )

    pd.DataFrame(
        per_sample_qc + [total_qc]
    ).to_csv(
        QC_TSV,
        sep="\t",
        index=False,
    )

    cell_qc.to_csv(
        CELL_QC,
        sep="\t",
        compression="gzip",
    )

    gene_qc.to_csv(
        GENE_QC,
        sep="\t",
        compression="gzip",
    )

    combined.uns["velocity_preparation"] = {
        "source_metadata": str(META_TSV),
        "source_umap": str(UMAP_TSV),
        "source_h5ad_dir": str(H5AD_DIR),
        "samples": SAMPLES,
        "annotation_column": ANNOTATION_COLUMN,
        "target_annotations": TARGET_ANNOTATIONS,
        "mouse_gene_rule": (
            "keep mm39/mm10 genes; remove species prefix; "
            "replace underscore with hyphen"
        ),
        "normalization_performed": False,
        "moments_performed": False,
        "velocity_model_performed": False,
    }

    print("\n[5/5] 保存合并后的 AnnData")

    combined.write_h5ad(
        OUTPUT_H5AD,
        compression="gzip",
    )

    print("\n完成：")
    print(f"  h5ad: {OUTPUT_H5AD}")
    print(f"  match summary: {MATCH_TSV}")
    print(f"  velocity QC: {QC_TSV}")
    print(f"  cell QC: {CELL_QC}")
    print(f"  gene QC: {GENE_QC}")
    print(
        f"  annotation counts: {ANNOTATION_COUNTS}"
    )

    print(
        "\n本脚本尚未运行 filter_and_normalize、"
        "moments、recover_dynamics 或 velocity。"
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(
            f"\nERROR: {exc}",
            file=sys.stderr,
        )
        sys.exit(1)
