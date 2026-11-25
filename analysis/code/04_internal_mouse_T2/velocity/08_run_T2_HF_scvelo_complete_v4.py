#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
T2毛囊上皮RNA velocity完整分析（core亚群正式版，scVelo新API与NumPy兼容检查）

正式纳入：
    ORS SB/HFSC
    uHF
    ORS B
    uCP
    mCP
    S100a8+CP
    IRS/CX

明确排除：
    unknow
    SG

主要步骤：
1. 从HF二次注释原始velocity对象中筛选core细胞；
2. 在筛选后的core细胞上重新统计spliced/unspliced QC及比例；
3. filter_and_normalize + moments；
4. stochastic velocity、velocity graph及可视化；
5. recover_dynamics + dynamical velocity + latent time；
6. latent-time热图、流场图、矢量图及单基因phase portrait；
7. 保存关键表格、PDF/PNG和AnnData中间对象。

注意：
- spliced/unspliced原始层来自上游velocity计数，本脚本不会重新比对或重新生成计数；
- “重新计算比例”指在筛选后的core细胞集合上重新汇总和统计；
- 使用Seurat二次重聚类的hf_umap作为X_umap展示坐标；
- scVelo的neighbors和moments在筛选后的表达空间中重新计算；
- 不人工指定root或end point。
"""

from __future__ import annotations

import json
import platform
import sys
import traceback
from importlib.metadata import version
from pathlib import Path
from typing import Any, Callable

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scvelo as scv
from scipy import sparse


#### 00. 路径与参数 ####

PROJECT_DIR = Path(
    "/home/data2/yanghe_niu/260227sc_density2_ref_mm39/02.velo"
)

INPUT_H5AD = (
    PROJECT_DIR
    / "04.seurat_merge"
    / "T2_HF_velocity_subannotated_raw.h5ad"
)

ANALYSIS_DIR = PROJECT_DIR / "05.HF_velocity_analysis"
H5AD_DIR = ANALYSIS_DIR / "h5ad"
TABLE_DIR = ANALYSIS_DIR / "tables"
FIGURE_DIR = ANALYSIS_DIR / "figures"
LOG_DIR = ANALYSIS_DIR / "logs"

for directory in [H5AD_DIR, TABLE_DIR, FIGURE_DIR, LOG_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

ANNOTATION_KEY = "velocity_annotation"
SAMPLE_KEY = "sample_id"
CONDITION_KEY = "condition"
REPLICATE_KEY = "replicate"
BASIS = "umap"

CORE_LABELS = [
    "ORS SB/HFSC",
    "uHF",
    "ORS B",
    "uCP",
    "mCP",
    "S100a8+CP",
    "IRS/CX",
]

EXCLUDED_LABELS = ["unknow", "SG"]

# scVelo参数
MIN_SHARED_COUNTS = 20
N_TOP_GENES = 2000
N_PCS = 30
N_NEIGHBORS = 30
N_JOBS = 16
RANDOM_STATE = 2026
N_HEATMAP_GENES = 300
N_CONVOLVE = 100

# 单基因展示候选。
# 数据为小鼠，因此优先使用小鼠符号；脚本会进行大小写不敏感匹配。
SCATTER_GENES = [
    "Itgb1",
    "Sox2",
    "Trp53",
    "Sox9",
    "Lhx2",
    "Krt17",
    "Krt79",
    "Lef1",
    "Msx2",
    "Gata3",
    "Krt71",
]

PHASE_PORTRAIT_GENES = [
    "Sox9",
    "Lhx2",
    "Krt17",
    "Krt79",
    "Lef1",
    "Msx2",
    "Gata3",
    "Krt71",
    "Krt25",
]

CORE_RAW = H5AD_DIR / "T2_HF_core_raw.h5ad"
CORE_PREPROCESSED = H5AD_DIR / "T2_HF_core_preprocessed.h5ad"
CORE_STOCHASTIC = H5AD_DIR / "T2_HF_core_stochastic.h5ad"
CORE_DYNAMICS = H5AD_DIR / "T2_HF_core_dynamics_recovered.h5ad"
CORE_FINAL = H5AD_DIR / "T2_HF_core_velocity_complete.h5ad"

RUN_CONFIG = TABLE_DIR / "T2_HF_velocity_run_config.json"
RUN_STATUS = TABLE_DIR / "T2_HF_velocity_run_status.tsv"


#### 01. 通用函数 ####

def log(message: str) -> None:
    print(message, flush=True)


def package_version(name: str) -> str:
    try:
        return version(name)
    except Exception:
        return "unknown"


def write_tsv(
    data: pd.DataFrame,
    path: Path,
    index: bool = False,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(path, sep="\t", index=index)


def save_current_figure(
    stem: str,
    width: float = 8,
    height: float = 6,
) -> None:
    """同时保存PDF和PNG，并关闭当前图。"""
    figure = plt.gcf()
    figure.set_size_inches(width, height)

    pdf = FIGURE_DIR / f"{stem}.pdf"
    png = FIGURE_DIR / f"{stem}.png"

    figure.savefig(
        pdf,
        dpi=300,
        bbox_inches="tight",
        format="pdf",
    )
    figure.savefig(
        png,
        dpi=300,
        bbox_inches="tight",
    )
    plt.close("all")


def safe_step(
    name: str,
    function: Callable[[], Any],
    status: list[dict[str, str]],
) -> Any:
    log(f"\n#### {name} ####")
    try:
        result = function()
        status.append(
            {"step": name, "status": "success", "message": ""}
        )
        return result
    except Exception as error:
        traceback.print_exc()
        status.append(
            {
                "step": name,
                "status": "failed",
                "message": str(error),
            }
        )
        return None


def matrix_sum_axis1(matrix: Any) -> np.ndarray:
    return np.asarray(matrix.sum(axis=1)).ravel()


def matrix_nnz_axis1(matrix: Any) -> np.ndarray:
    if sparse.issparse(matrix):
        return np.asarray((matrix > 0).sum(axis=1)).ravel()
    return np.count_nonzero(matrix, axis=1)


def ensure_input(adata: ad.AnnData) -> None:
    required_obs = {
        ANNOTATION_KEY,
        SAMPLE_KEY,
        CONDITION_KEY,
        REPLICATE_KEY,
    }
    missing_obs = sorted(required_obs - set(adata.obs.columns))
    if missing_obs:
        raise RuntimeError(
            "输入对象缺少obs列：" + ", ".join(missing_obs)
        )

    for layer in ["spliced", "unspliced"]:
        if layer not in adata.layers:
            raise RuntimeError(f"输入对象缺少layer：{layer}")

    if "X_umap" not in adata.obsm:
        raise RuntimeError("输入对象缺少obsm['X_umap']。")

    if not adata.obs_names.is_unique:
        raise RuntimeError("obs_names存在重复。")

    if not adata.var_names.is_unique:
        raise RuntimeError("var_names存在重复。")


def match_genes(
    requested: list[str],
    available: pd.Index,
) -> list[str]:
    """大小写不敏感匹配基因，并保持请求顺序。"""
    lookup: dict[str, str] = {}
    for gene in available.astype(str):
        lookup.setdefault(gene.upper(), gene)

    matched: list[str] = []
    for gene in requested:
        hit = lookup.get(gene.upper())
        if hit is not None and hit not in matched:
            matched.append(hit)
    return matched


def calculate_subset_velocity_qc(
    adata: ad.AnnData,
) -> pd.DataFrame:
    """
    在筛选后的core细胞上重新计算每个细胞的
    spliced/unspliced counts、检测基因数和比例。
    """
    qc = adata.obs[
        [
            ANNOTATION_KEY,
            SAMPLE_KEY,
            CONDITION_KEY,
            REPLICATE_KEY,
        ]
    ].copy()

    qc.insert(0, "cell_id", adata.obs_names.astype(str))

    qc["spliced_counts"] = matrix_sum_axis1(
        adata.layers["spliced"]
    )
    qc["unspliced_counts"] = matrix_sum_axis1(
        adata.layers["unspliced"]
    )

    if "ambiguous" in adata.layers:
        qc["ambiguous_counts"] = matrix_sum_axis1(
            adata.layers["ambiguous"]
        )
    else:
        qc["ambiguous_counts"] = 0.0

    qc["spliced_genes"] = matrix_nnz_axis1(
        adata.layers["spliced"]
    )
    qc["unspliced_genes"] = matrix_nnz_axis1(
        adata.layers["unspliced"]
    )

    total_su = (
        qc["spliced_counts"]
        + qc["unspliced_counts"]
    )

    total_all = (
        total_su
        + qc["ambiguous_counts"]
    )

    qc["unspliced_fraction_of_spliced_unspliced"] = (
        qc["unspliced_counts"]
        / total_su.replace(0, np.nan)
    )
    qc["spliced_fraction_all_layers"] = (
        qc["spliced_counts"]
        / total_all.replace(0, np.nan)
    )
    qc["unspliced_fraction_all_layers"] = (
        qc["unspliced_counts"]
        / total_all.replace(0, np.nan)
    )
    qc["ambiguous_fraction_all_layers"] = (
        qc["ambiguous_counts"]
        / total_all.replace(0, np.nan)
    )

    return qc


def summarize_qc(
    qc: pd.DataFrame,
    group_columns: list[str],
) -> pd.DataFrame:
    metrics = [
        "spliced_counts",
        "unspliced_counts",
        "ambiguous_counts",
        "spliced_genes",
        "unspliced_genes",
        "unspliced_fraction_of_spliced_unspliced",
        "spliced_fraction_all_layers",
        "unspliced_fraction_all_layers",
        "ambiguous_fraction_all_layers",
    ]

    summary = (
        qc.groupby(group_columns, observed=True)[metrics]
        .agg(["count", "sum", "median", "mean"])
    )
    summary.columns = [
        "_".join(str(value) for value in column if str(value))
        for column in summary.columns.to_flat_index()
    ]
    return summary.reset_index()


def plot_embedding_category(
    adata: ad.AnnData,
    color: str,
    stem: str,
) -> None:
    sc.pl.embedding(
        adata,
        basis=BASIS,
        color=color,
        frameon=False,
        legend_loc="right margin",
        show=False,
    )
    save_current_figure(stem, width=9, height=6)


def plot_stream(
    adata: ad.AnnData,
    vkey: str,
    color: str,
    stem: str,
    cmap: str | None = None,
) -> None:
    kwargs: dict[str, Any] = {
        "adata": adata,
        "basis": BASIS,
        "vkey": vkey,
        "color": color,
        "density": 1.2,
        "smooth": 0.8,
        "min_mass": 1,
        "frameon": False,
        "show": False,
    }
    if cmap is not None:
        kwargs["cmap"] = cmap

    scv.pl.velocity_embedding_stream(**kwargs)
    save_current_figure(stem, width=9, height=6)


def plot_arrows(
    adata: ad.AnnData,
    vkey: str,
    color: str,
    stem: str,
) -> None:
    scv.pl.velocity_embedding(
        adata,
        basis=BASIS,
        vkey=vkey,
        color=color,
        arrow_size=1.5,
        arrow_length=3,
        frameon=False,
        show=False,
    )
    save_current_figure(stem, width=9, height=6)


def export_velocity_metrics(
    adata: ad.AnnData,
    vkey: str,
    prefix: str,
) -> None:
    possible_metrics = [
        f"{vkey}_length",
        f"{vkey}_confidence",
        "root_cells",
        "end_points",
        "velocity_pseudotime",
        "latent_time",
    ]
    metrics = [
        column
        for column in possible_metrics
        if column in adata.obs.columns
    ]

    cell_columns = [
        ANNOTATION_KEY,
        SAMPLE_KEY,
        CONDITION_KEY,
        REPLICATE_KEY,
    ] + metrics

    cell_table = adata.obs[cell_columns].copy()
    cell_table.insert(0, "cell_id", adata.obs_names.astype(str))

    write_tsv(
        cell_table,
        TABLE_DIR / f"{prefix}_cell_metrics.tsv",
    )

    if metrics:
        summary = (
            adata.obs.assign(
                **{
                    ANNOTATION_KEY:
                        adata.obs[ANNOTATION_KEY].astype(str),
                    SAMPLE_KEY:
                        adata.obs[SAMPLE_KEY].astype(str),
                    CONDITION_KEY:
                        adata.obs[CONDITION_KEY].astype(str),
                }
            )
            .groupby(
                [
                    ANNOTATION_KEY,
                    SAMPLE_KEY,
                    CONDITION_KEY,
                ],
                observed=True,
            )[metrics]
            .agg(["count", "mean", "median", "std"])
        )
        summary.columns = [
            "_".join(str(value) for value in column if str(value))
            for column in summary.columns.to_flat_index()
        ]
        write_tsv(
            summary.reset_index(),
            TABLE_DIR / f"{prefix}_metrics_by_sample.tsv",
        )


#### 02. 配置与读取 ####

status_rows: list[dict[str, str]] = []

config = {
    "python": sys.version,
    "platform": platform.platform(),
    "scanpy": package_version("scanpy"),
    "scvelo": package_version("scvelo"),
    "anndata": package_version("anndata"),
    "input_h5ad": str(INPUT_H5AD),
    "core_labels": CORE_LABELS,
    "excluded_labels": EXCLUDED_LABELS,
    "min_shared_counts": MIN_SHARED_COUNTS,
    "n_top_genes": N_TOP_GENES,
    "n_pcs": N_PCS,
    "n_neighbors": N_NEIGHBORS,
    "n_jobs": N_JOBS,
    "n_heatmap_genes": N_HEATMAP_GENES,
    "n_convolve": N_CONVOLVE,
}

RUN_CONFIG.write_text(
    json.dumps(config, ensure_ascii=False, indent=2),
    encoding="utf-8",
)

# scVelo 0.3.4 stochastic velocity与NumPy 2.x存在已知标量赋值兼容问题。
# 不在脚本内对第三方库进行monkey patch，以免改变统计实现。
numpy_major = int(np.__version__.split(".", maxsplit=1)[0])
scvelo_version = package_version("scvelo")
if numpy_major >= 2 and scvelo_version.startswith("0.3."):
    raise RuntimeError(
        "检测到不兼容环境："
        f"scvelo={scvelo_version}, numpy={np.__version__}。"
        "scVelo 0.3.x的stochastic回归在NumPy 2.x下存在已知错误。"
        "请将NumPy固定为1.26.4后重新运行。"
    )

if not INPUT_H5AD.is_file():
    raise FileNotFoundError(f"未找到输入文件：{INPUT_H5AD}")

adata_all = sc.read_h5ad(INPUT_H5AD)
ensure_input(adata_all)

adata_all.obs[ANNOTATION_KEY] = (
    adata_all.obs[ANNOTATION_KEY].astype(str)
)

observed_labels = set(
    adata_all.obs[ANNOTATION_KEY].unique()
)
missing_labels = sorted(set(CORE_LABELS) - observed_labels)
if missing_labels:
    raise RuntimeError(
        "输入对象缺少正式core亚群："
        + ", ".join(missing_labels)
    )

log(f"输入对象：{adata_all.n_obs} cells × {adata_all.n_vars} genes")
log(
    adata_all.obs[ANNOTATION_KEY]
    .value_counts()
    .to_string()
)


#### 03. 筛选core细胞并重新计算spliced/unspliced QC ####

keep = adata_all.obs[ANNOTATION_KEY].isin(CORE_LABELS)
adata_core = adata_all[keep].copy()

adata_core.obs[ANNOTATION_KEY] = pd.Categorical(
    adata_core.obs[ANNOTATION_KEY].astype(str),
    categories=CORE_LABELS,
    ordered=True,
)

adata_core.uns["included_velocity_annotations"] = CORE_LABELS
adata_core.uns["excluded_velocity_annotations"] = EXCLUDED_LABELS

log(
    f"\n正式core对象："
    f"{adata_core.n_obs} cells × {adata_core.n_vars} genes"
)
log(
    adata_core.obs[ANNOTATION_KEY]
    .value_counts()
    .to_string()
)

# 保存尚未过滤/归一化的core对象。
adata_core.write_h5ad(CORE_RAW, compression="gzip")

core_qc = calculate_subset_velocity_qc(adata_core)

write_tsv(
    core_qc,
    TABLE_DIR / "T2_HF_core_cell_spliced_unspliced_qc.tsv.gz",
)

write_tsv(
    summarize_qc(core_qc, [SAMPLE_KEY]),
    TABLE_DIR / "T2_HF_core_spliced_unspliced_by_sample.tsv",
)

write_tsv(
    summarize_qc(core_qc, [CONDITION_KEY]),
    TABLE_DIR / "T2_HF_core_spliced_unspliced_by_condition.tsv",
)

write_tsv(
    summarize_qc(core_qc, [ANNOTATION_KEY]),
    TABLE_DIR / "T2_HF_core_spliced_unspliced_by_annotation.tsv",
)

write_tsv(
    summarize_qc(
        core_qc,
        [ANNOTATION_KEY, SAMPLE_KEY, CONDITION_KEY],
    ),
    TABLE_DIR
    / "T2_HF_core_spliced_unspliced_by_annotation_sample.tsv",
)

global_qc = pd.DataFrame(
    {
        "item": [
            "n_cells",
            "n_genes_raw",
            "spliced_total",
            "unspliced_total",
            "ambiguous_total",
            "median_spliced_counts_per_cell",
            "median_unspliced_counts_per_cell",
            "median_spliced_genes_per_cell",
            "median_unspliced_genes_per_cell",
            "unspliced_fraction_of_spliced_unspliced",
            "spliced_fraction_all_layers",
            "unspliced_fraction_all_layers",
            "ambiguous_fraction_all_layers",
        ],
        "value": [
            adata_core.n_obs,
            adata_core.n_vars,
            core_qc["spliced_counts"].sum(),
            core_qc["unspliced_counts"].sum(),
            core_qc["ambiguous_counts"].sum(),
            core_qc["spliced_counts"].median(),
            core_qc["unspliced_counts"].median(),
            core_qc["spliced_genes"].median(),
            core_qc["unspliced_genes"].median(),
            (
                core_qc["unspliced_counts"].sum()
                / (
                    core_qc["spliced_counts"].sum()
                    + core_qc["unspliced_counts"].sum()
                )
            ),
            (
                core_qc["spliced_counts"].sum()
                / (
                    core_qc["spliced_counts"].sum()
                    + core_qc["unspliced_counts"].sum()
                    + core_qc["ambiguous_counts"].sum()
                )
            ),
            (
                core_qc["unspliced_counts"].sum()
                / (
                    core_qc["spliced_counts"].sum()
                    + core_qc["unspliced_counts"].sum()
                    + core_qc["ambiguous_counts"].sum()
                )
            ),
            (
                core_qc["ambiguous_counts"].sum()
                / (
                    core_qc["spliced_counts"].sum()
                    + core_qc["unspliced_counts"].sum()
                    + core_qc["ambiguous_counts"].sum()
                )
            ),
        ],
    }
)
write_tsv(
    global_qc,
    TABLE_DIR / "T2_HF_core_spliced_unspliced_global_summary.tsv",
)

for color in [ANNOTATION_KEY, SAMPLE_KEY, CONDITION_KEY]:
    plot_embedding_category(
        adata_core,
        color=color,
        stem=f"T2_HF_core_raw_umap_{color}",
    )


#### 04. 预处理：filter_and_normalize + moments ####

def run_preprocessing() -> None:
    # 当前scVelo稳定版的filter_and_normalize不再负责高变基因筛选；
    # n_top_genes若直接传入会被错误转交给normalize_per_cell。
    #
    # 因此明确拆分为：
    # 1）基于spliced/unspliced共享计数过滤；
    # 2）归一化X、spliced和unspliced；
    # 3）只对X进行log1p；
    # 4）在log-normalized X上筛选高变基因；
    # 5）保留高变基因及预设毛囊候选基因；
    # 6）重新计算PCA、neighbors和moments。

    n_genes_before = adata_core.n_vars

    scv.pp.filter_and_normalize(
        adata_core,
        min_shared_counts=MIN_SHARED_COUNTS,
        layers_normalize=["X", "spliced", "unspliced"],
    )

    n_genes_after_shared_filter = adata_core.n_vars

    # log1p仅作用于X，不对spliced/unspliced层取对数。
    sc.pp.log1p(adata_core)

    # Scanpy的seurat flavor要求输入log-normalized表达矩阵。
    sc.pp.highly_variable_genes(
        adata_core,
        n_top_genes=min(N_TOP_GENES, adata_core.n_vars),
        flavor="seurat",
        subset=False,
        inplace=True,
    )

    # 为单基因展示保留预先指定的毛囊相关候选基因。
    retain_requested = match_genes(
        list(dict.fromkeys(SCATTER_GENES + PHASE_PORTRAIT_GENES)),
        adata_core.var_names,
    )

    selected_mask = adata_core.var["highly_variable"].to_numpy().copy()
    if retain_requested:
        selected_mask |= adata_core.var_names.isin(retain_requested)

    selected_genes = adata_core.var_names[selected_mask].astype(str).tolist()

    gene_selection_table = pd.DataFrame(
        {
            "gene": adata_core.var_names.astype(str),
            "highly_variable": adata_core.var["highly_variable"].to_numpy(),
            "retained_requested_gene": adata_core.var_names.isin(
                retain_requested
            ),
            "selected_for_velocity": selected_mask,
        }
    )

    write_tsv(
        gene_selection_table,
        TABLE_DIR / "T2_HF_velocity_gene_selection.tsv.gz",
    )

    preprocessing_summary = pd.DataFrame(
        {
            "item": [
                "n_genes_before_shared_filter",
                "n_genes_after_shared_filter",
                "n_highly_variable",
                "n_requested_genes_retained",
                "n_genes_selected_for_velocity",
            ],
            "value": [
                n_genes_before,
                n_genes_after_shared_filter,
                int(adata_core.var["highly_variable"].sum()),
                len(retain_requested),
                len(selected_genes),
            ],
        }
    )

    write_tsv(
        preprocessing_summary,
        TABLE_DIR / "T2_HF_preprocessing_gene_summary.tsv",
    )

    adata_core._inplace_subset_var(selected_mask)

    # 删除可能由上游全对象遗留的邻居图，确保在core子集上重新计算。
    for key in ["neighbors"]:
        if key in adata_core.uns:
            del adata_core.uns[key]

    for key in ["distances", "connectivities"]:
        if key in adata_core.obsp:
            del adata_core.obsp[key]

    # 按scVelo新API要求，先显式使用Scanpy计算PCA和neighbors，
    # 再由scVelo基于connectivities计算一阶/二阶moments。
    n_pcs_use = min(N_PCS, adata_core.n_vars - 1, adata_core.n_obs - 1)
    n_neighbors_use = min(N_NEIGHBORS, adata_core.n_obs - 1)

    sc.tl.pca(
        adata_core,
        n_comps=n_pcs_use,
        svd_solver="arpack",
        random_state=RANDOM_STATE,
    )

    sc.pp.neighbors(
        adata_core,
        n_neighbors=n_neighbors_use,
        n_pcs=n_pcs_use,
        random_state=RANDOM_STATE,
    )

    scv.pp.moments(
        adata_core,
        n_pcs=None,
        n_neighbors=None,
    )

    adata_core.uns["velocity_analysis_parameters"] = config
    adata_core.uns["velocity_selected_genes"] = selected_genes
    adata_core.uns["velocity_retained_requested_genes"] = retain_requested

    adata_core.write_h5ad(
        CORE_PREPROCESSED,
        compression="gzip",
    )

if CORE_PREPROCESSED.is_file():
    log(
        "\n检测到已完成的core预处理对象，"
        "跳过filter/normalize/PCA/neighbors/moments："
    )
    log(f"  {CORE_PREPROCESSED}")
    status_rows.append(
        {
            "step": "01_filter_normalize_moments",
            "status": "reused",
            "message": str(CORE_PREPROCESSED),
        }
    )
else:
    safe_step(
        "01_filter_normalize_moments",
        run_preprocessing,
        status_rows,
    )

if not CORE_PREPROCESSED.is_file():
    write_tsv(pd.DataFrame(status_rows), RUN_STATUS)
    raise RuntimeError("预处理失败，已终止。")

adata_core = sc.read_h5ad(CORE_PREPROCESSED)


#### 05. stochastic RNA velocity ####

def run_stochastic_velocity() -> None:
    scv.tl.velocity(
        adata_core,
        mode="stochastic",
        vkey="stochastic_velocity",
    )

    scv.tl.velocity_graph(
        adata_core,
        vkey="stochastic_velocity",
        n_jobs=N_JOBS,
    )

    scv.tl.velocity_confidence(
        adata_core,
        vkey="stochastic_velocity",
    )

    # 自动推断root/end及velocity pseudotime。
    scv.tl.terminal_states(
        adata_core,
        vkey="stochastic_velocity",
    )

    scv.tl.velocity_pseudotime(
        adata_core,
        vkey="stochastic_velocity",
    )

    # 5.1 细胞亚型流场图
    plot_stream(
        adata_core,
        vkey="stochastic_velocity",
        color=ANNOTATION_KEY,
        stem="T2_HF_stochastic_stream_celltype",
    )

    # 5.2 矢量图
    plot_arrows(
        adata_core,
        vkey="stochastic_velocity",
        color=ANNOTATION_KEY,
        stem="T2_HF_stochastic_arrows_celltype",
    )

    # 5.3 velocity confidence
    if "stochastic_velocity_confidence" in adata_core.obs:
        plot_embedding_category(
            adata_core,
            color="stochastic_velocity_confidence",
            stem="T2_HF_stochastic_velocity_confidence",
        )

    # 5.4 用户指定的单基因表达散点图
    scatter_genes = match_genes(
        SCATTER_GENES,
        adata_core.var_names,
    )
    write_tsv(
        pd.DataFrame(
            {
                "requested_gene": SCATTER_GENES,
                "matched": [
                    next(
                        (
                            hit
                            for hit in scatter_genes
                            if hit.upper() == gene.upper()
                        ),
                        "",
                    )
                    for gene in SCATTER_GENES
                ],
            }
        ),
        TABLE_DIR / "T2_HF_requested_scatter_gene_match.tsv",
    )

    if scatter_genes:
        scv.pl.scatter(
            adata_core,
            basis=BASIS,
            color=scatter_genes,
            frameon=False,
            show=False,
        )
        save_current_figure(
            "T2_HF_stochastic_selected_gene_expression",
            width=max(10, len(scatter_genes) * 3),
            height=4,
        )

    export_velocity_metrics(
        adata_core,
        vkey="stochastic_velocity",
        prefix="T2_HF_stochastic",
    )

    adata_core.write_h5ad(
        CORE_STOCHASTIC,
        compression="gzip",
    )

safe_step(
    "02_stochastic_velocity",
    run_stochastic_velocity,
    status_rows,
)

if not CORE_STOCHASTIC.is_file():
    write_tsv(pd.DataFrame(status_rows), RUN_STATUS)
    raise RuntimeError("stochastic velocity失败，已终止。")

adata_core = sc.read_h5ad(CORE_STOCHASTIC)


#### 06. recover_dynamics ####

def run_recover_dynamics() -> None:
    scv.tl.recover_dynamics(
        adata_core,
        n_jobs=N_JOBS,
    )

    fit_columns = [
        column
        for column in [
            "fit_alpha",
            "fit_beta",
            "fit_gamma",
            "fit_t_",
            "fit_scaling",
            "fit_likelihood",
            "fit_varx",
        ]
        if column in adata_core.var.columns
    ]

    if fit_columns:
        fit_table = adata_core.var[fit_columns].copy()
        fit_table.insert(
            0,
            "gene",
            adata_core.var_names.astype(str),
        )
        if "fit_likelihood" in fit_table.columns:
            fit_table = fit_table.sort_values(
                "fit_likelihood",
                ascending=False,
            )

        write_tsv(
            fit_table,
            TABLE_DIR / "T2_HF_dynamical_gene_fit_parameters.tsv",
        )

    adata_core.write_h5ad(
        CORE_DYNAMICS,
        compression="gzip",
    )

safe_step(
    "03_recover_dynamics",
    run_recover_dynamics,
    status_rows,
)

if not CORE_DYNAMICS.is_file():
    write_tsv(pd.DataFrame(status_rows), RUN_STATUS)
    raise RuntimeError("recover_dynamics失败，已终止。")

adata_core = sc.read_h5ad(CORE_DYNAMICS)


#### 07. dynamical velocity + latent time ####

def run_dynamical_velocity() -> None:
    scv.tl.velocity(
        adata_core,
        mode="dynamical",
        vkey="dynamical_velocity",
    )

    scv.tl.velocity_graph(
        adata_core,
        vkey="dynamical_velocity",
        n_jobs=N_JOBS,
    )

    scv.tl.velocity_confidence(
        adata_core,
        vkey="dynamical_velocity",
    )

    scv.tl.terminal_states(
        adata_core,
        vkey="dynamical_velocity",
    )

    scv.tl.velocity_pseudotime(
        adata_core,
        vkey="dynamical_velocity",
    )

    scv.tl.latent_time(
        adata_core,
        vkey="dynamical_velocity",
    )

    # 7.1 latent time散点图
    scv.pl.scatter(
        adata_core,
        basis=BASIS,
        color="latent_time",
        cmap="coolwarm",
        frameon=False,
        show=False,
    )
    save_current_figure(
        "T2_HF_dynamical_latent_time",
        width=8,
        height=6,
    )

    # 7.2 以细胞亚型着色的dynamical流场图
    plot_stream(
        adata_core,
        vkey="dynamical_velocity",
        color=ANNOTATION_KEY,
        stem="T2_HF_dynamical_stream_celltype",
    )

    # 7.3 以latent time着色的流场图
    plot_stream(
        adata_core,
        vkey="dynamical_velocity",
        color="latent_time",
        cmap="coolwarm",
        stem="T2_HF_dynamical_stream_latent_time",
    )

    # 7.4 dynamical矢量图
    plot_arrows(
        adata_core,
        vkey="dynamical_velocity",
        color=ANNOTATION_KEY,
        stem="T2_HF_dynamical_arrows_celltype",
    )

    # 7.5 root、end point、velocity pseudotime和confidence
    for color in [
        "root_cells",
        "end_points",
        "velocity_pseudotime",
        "dynamical_velocity_confidence",
    ]:
        if color in adata_core.obs.columns:
            plot_embedding_category(
                adata_core,
                color=color,
                stem=f"T2_HF_dynamical_{color}",
            )

    export_velocity_metrics(
        adata_core,
        vkey="dynamical_velocity",
        prefix="T2_HF_dynamical",
    )

    adata_core.write_h5ad(
        CORE_FINAL,
        compression="gzip",
    )

safe_step(
    "04_dynamical_velocity_latent_time",
    run_dynamical_velocity,
    status_rows,
)

if not CORE_FINAL.is_file():
    write_tsv(pd.DataFrame(status_rows), RUN_STATUS)
    raise RuntimeError("dynamical velocity或latent time失败。")

adata_core = sc.read_h5ad(CORE_FINAL)


#### 08. latent-time动态基因热图 ####

def run_latent_time_heatmap() -> None:
    if "fit_likelihood" not in adata_core.var.columns:
        raise RuntimeError("var中缺少fit_likelihood。")

    likelihood = (
        adata_core.var["fit_likelihood"]
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
        .sort_values(ascending=False)
    )

    top_genes = likelihood.index[
        : min(N_HEATMAP_GENES, len(likelihood))
    ].tolist()

    if not top_genes:
        raise RuntimeError("没有可用于热图的高fit_likelihood基因。")

    write_tsv(
        pd.DataFrame(
            {
                "rank": np.arange(1, len(top_genes) + 1),
                "gene": top_genes,
                "fit_likelihood": likelihood.loc[top_genes].values,
            }
        ),
        TABLE_DIR / "T2_HF_top_fit_likelihood_genes_for_heatmap.tsv",
    )

    scv.pl.heatmap(
        adata_core,
        var_names=top_genes,
        sortby="latent_time",
        col_color=ANNOTATION_KEY,
        n_convolve=N_CONVOLVE,
        figsize=(14, 18),
        show=False,
    )
    save_current_figure(
        "T2_HF_latent_time_top300_gene_heatmap",
        width=14,
        height=18,
    )

safe_step(
    "05_latent_time_heatmap",
    run_latent_time_heatmap,
    status_rows,
)


#### 09. 单基因dynamical phase portrait ####

def run_phase_portraits() -> None:
    phase_genes = match_genes(
        PHASE_PORTRAIT_GENES,
        adata_core.var_names,
    )

    fit_available = [
        gene
        for gene in phase_genes
        if (
            gene in adata_core.var_names
            and "fit_likelihood" in adata_core.var.columns
            and pd.notna(adata_core.var.loc[gene, "fit_likelihood"])
        )
    ]

    write_tsv(
        pd.DataFrame(
            {
                "requested_gene": PHASE_PORTRAIT_GENES,
                "matched_gene": [
                    next(
                        (
                            hit
                            for hit in phase_genes
                            if hit.upper() == gene.upper()
                        ),
                        "",
                    )
                    for gene in PHASE_PORTRAIT_GENES
                ],
                "used_for_phase_portrait": [
                    any(
                        hit.upper() == gene.upper()
                        for hit in fit_available
                    )
                    for gene in PHASE_PORTRAIT_GENES
                ],
            }
        ),
        TABLE_DIR / "T2_HF_phase_portrait_gene_match.tsv",
    )

    if not fit_available:
        raise RuntimeError(
            "候选基因中没有成功完成动力学拟合的基因。"
        )

    # 每个基因单独输出，避免多基因图过于拥挤。
    for gene in fit_available:
        scv.pl.velocity(
            adata_core,
            var_names=[gene],
            vkey="dynamical_velocity",
            color=ANNOTATION_KEY,
            show=False,
        )
        safe_gene = "".join(
            character
            if character.isalnum() or character in "._-"
            else "_"
            for character in gene
        )
        save_current_figure(
            f"T2_HF_phase_portrait_{safe_gene}",
            width=7,
            height=5,
        )

safe_step(
    "06_single_gene_phase_portraits",
    run_phase_portraits,
    status_rows,
)


#### 10. 最终保存与状态输出 ####

# 再保存一次，确保后续绘图中新增的信息一并保留。
adata_core.write_h5ad(
    CORE_FINAL,
    compression="gzip",
)

write_tsv(
    pd.DataFrame(status_rows),
    RUN_STATUS,
)

log("\n完整分析结束。")
log(f"状态表：{RUN_STATUS}")
log(f"最终AnnData：{CORE_FINAL}")
log(f"图形目录：{FIGURE_DIR}")
log(f"表格目录：{TABLE_DIR}")
