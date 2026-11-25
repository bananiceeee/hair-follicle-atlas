# 正式绘图入口与运行顺序（2026-11-08）

此目录的01–09是实际绘图实现，不是单行source转发。以后直接编辑这里对应的绘图段。
本轮未执行任何R代码，下面是给用户的重绘指令；旧PNG/PDF仍可能显示旧标签。

## 先运行三次注释与映射的四个脚本

在新的R会话中逐个完整source，从每份文件第1行运行；不用先source共享文件，入口会自动加载。

```r
options(aroh.reuse_T2_primary = FALSE,
        aroh.plot_suffix = "", aroh.export_pattern = NULL,
        aroh.full_marker_panels = FALSE)
source("D:/Desktop/water/AROH_thesis_archive/code/05_plotting/02_plot_goat_atlas.R", encoding="UTF-8")
source("D:/Desktop/water/AROH_thesis_archive/code/05_plotting/03_plot_goat_projection.R", encoding="UTF-8")
source("D:/Desktop/water/AROH_thesis_archive/code/05_plotting/04_plot_T2_primary.R", encoding="UTF-8")
source("D:/Desktop/water/AROH_thesis_archive/code/05_plotting/05_plot_T2_secondary.R", encoding="UTF-8")
```

默认直接覆盖同名图；每张同时导出PDF和600 dpi PNG。想保留修改版时先设置options(aroh.plot_suffix="_rev1")，定稿时再恢复空字符串。
每份对象较大，建议一份运行完检查图片后再运行下一份，必要时重启R。读取已有对象只准备表达绘图层，不重聚类、不重算UMAP、不重算AddModuleScore。

| 顺序 | 实际脚本 | 主要输出 |
|---|---|---|
| 01，可选 | 01_plot_bulk_programs.R | Fig1/supplement/01_bulk_definition 与02_metagene_QC；这次群名改动不要求重跑它 |
| 02，必跑 | 02_plot_goat_atlas.R | Fig1/main山羊注释UMAP、正式marker；Fig1/supplement/08_annotation_markers同marker的c0/c1…核对图 |
| 03，必跑 | 03_plot_goat_projection.R | Fig2/main得分热图、7集合单独UMAP、3个seed表达UMAP；Fig1/main UpSet、对应附图；山羊ORS/CP新标签同步 |
| 04，必跑 | 04_plot_T2_primary.R | Fig4/main初次注释UMAP、marker和细胞组成；Fig4/supplement/04_annotation_markers同marker按cluster核对图 |
| 05，必跑 | 05_plot_T2_secondary.R | Fig5/main二次注释UMAP、marker和细胞组成；Fig5/supplement/04_annotation_markers同marker按cluster核对图 |
| 06，后续可跑 | 06_plot_T2_candidate_genes.R | Fig5/main二次候选基因表达UMAP、小提琴、DotPlot、样本汇总；Fig5/source_data/gene_explore图源表 |
| 07，按需 | 07_plot_HF_DEG.R | Fig5/main/HF_subtype_DEG_compact_M_vs_X.pdf及PNG；读取既有二次pseudobulk结果 |
| 08，按需 | 08_plot_T2_Augur.R | Fig5/main/secondary_Augur_AUC.pdf及PNG；默认跳过旧primary结果 |
| 09，按需 | 09_plot_T2_CellChat.R | Fig5/supplement/03_CellChat/HF；默认跳过旧primary结果 |
| 12，重画S2前 | 12_plot_annotation_review_and_S1_S2.R | 直接到Fig2/supplement/03_mapping_stability，输出匹配率、top50/top100稳定性两张图，不再输出到results核查目录 |
| 13，组附图时 | 13_assemble_S1_S2.py | FigS1/main、FigS2/main组图草稿；用Python执行，需先跑02、03、12 |
| 14，可选 | 14_plot_full_annotation_panels_optional.R | 历史大panel按cluster的多页PDF与逐页PNG，分别到Fig1/supplement/10_full_marker_panels、Fig4/5的supplement/05_full_marker_panels |

11和11b是只为追溯保留的审计工具；日常重绘不需要运行，也不要求用户浏览results。
如果确实想在04/05里也输出逐组大panel，可在运行前设置options(aroh.full_marker_panels=TRUE)，正文及精确cluster核对图始终会输出，不受此开关影响。

## 三套正式marker唯一修改位置

`D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R` 的paper_marker_panels。
主图和c0/c1…附图读取同一份panel；顺序、基因匹配、RNA层、色标与点大小一致。颜色是按基因跨当前分组标准化的平均表达，分别按cell type和cluster计算，因此两张图颜色不会逐点完全相同。
字7 pt、图例6 pt；二次marker155 mm宽、逐行3.6 mm加页边留白；前两张因基因较多宽170/175 mm，保持相同字号和点大小。UMAP点层600 dpi，文字和图例保留矢量。

## 输入与注释

- 山羊：D:/Desktop/water/01.data/public/SingleCell_Skin/rds/04_GSE182474_custom_annotated_final.rds
- 映射：D:/Desktop/water/02.progress/02.projection_to_scRNA_AddModuleScore_clean/01.goat_skin/rds/goat_skin_with_AddModuleScore.rds
- 小鼠初次：D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/rds/04_T2_annotated_final.rds
- 小鼠二次：D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds
- 小鼠当前采用注释：D:/Desktop/water/AROH_thesis_archive/inputs/manual_annotations/T2_whole_skin_paper_final.csv
- 山羊当前采用注释：D:/Desktop/water/AROH_thesis_archive/inputs/manual_annotations/goat_skin_paper_final.csv

本轮不需要运行01_primary/04_apply或02_HF_secondary/01_recluster等分析脚本；绘图直接在内存应用论文注释，不保存覆盖旧RDS。


## RNA velocity 当前状态

其历史Python实现集中到code/04_internal_mouse_T2/velocity；图先放Fig5/supplement/02_velocity_pending。已核查但尚未定稿，不需要混入本轮R重绘。该目录README_结果检查.md列出可解释信号和根状态未识别等限制。

## 2026-11-09 图件重绘

从对应文件第 1 行完整运行。以下入口读取现有 RDS、计数矩阵和结果表，输出 PDF 与 PNG。原始 RDS、注释和统计结果沿用。X、M 在图内显示为 L、H，追溯文件名保留原代码。推荐每次在新 R 会话运行一个入口。

| 入口 | 输出位置及内容 |
|---|---|
| 01_plot_bulk_programs.R | figures/Fig1/supplement/01_bulk_definition 中的 F2E 去掉标题和副标题。仅改 F2E 时可设置 `options(aroh.export_pattern = "F2E_seed_gene_evidence_matrix")`。 |
| 02_plot_goat_atlas.R | figures/Fig1/main 的图谱 UMAP 和正式 marker DotPlot。QC 前后对照在 supplement/03_QC，细胞组成在 supplement/06_composition。 |
| 04_plot_T2_primary.R | figures/Fig4/main 的合并、拆分 UMAP 与 marker、组成图。逐细胞 QC 小提琴在 supplement/03_QC。两个候选基因 DotPlot 在 supplement/06_candidate_expression。 |
| 05_plot_T2_secondary.R | figures/Fig5/main 的二次亚群 UMAP、marker、组成。原始亚群和初次来源标签的 UMAP 在 supplement/09_annotation_UMAP。 |
| 06_plot_T2_candidate_genes.R | figures/Fig5/main 的 01_X_M_lineage_UMAP（图内 L/H）。六基因表达图在 Fig5/supplement/10_candidate_expression。Krt5、Krt79、Il11ra1、Nr4a1 的合并 RNA 表达 UMAP 和各单图在 Fig6/main。 |
| 07_plot_HF_DEG.R | figures/Fig5/main 的亚群配对 pseudobulk 火山图。每群按调整 P 值排序标最多 5 个显著基因，同值按绝对 log2FC、基因名排序。 |
| 08_plot_T2_Augur.R | figures/Fig5/main 的亚群色 AUC 版和 supplement/08_Augur_overview 的 current_blue 版来自同一张现行 AUC 表。 |
| 13_assemble_S1_S2.py | 需要拼附图时，读取新 QC 对照和现有匹配率、top50/top100 得分，输出至 figures/FigS1/main、FigS2/main。 |

山羊 QC 输入已由公开数据作者预处理，13,051 个细胞通过本地规则。无有效线粒体基因，附图只显示 UMI 和检测基因数。小鼠 QC 前从六个原始 `filter_matrix`、`raw_matrix` 特征名和物种判定表恢复；QC 后显示最终对象。配对小提琴同一指标共用纵轴。每个小鼠样本的细胞数与三项中位数已用原始 QC 汇总核对。

附图 2 保留最终七个集合在同一山羊图谱上的 top50/top100 对照。top30、top200 和 all 属于早期候选范围，按各类集合实际可用的档位记录在定义结果中，不与现行七集合的配对结果混用。

同步新版亚群配色到 Fig5 主图流线、并重绘 RNA velocity 附图 phase portrait 时，在 PowerShell 运行：

```powershell
& "D:/Desktop/water/AROH_thesis_archive/.runtime/velocity_py312/Scripts/python.exe" "D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/velocity/12_refresh_velocity_current_annotation.py" --paper-figures
```

该命令读取现行已保存的模型，刷新 Fig5/supplement/02_velocity_pending 下的 phase portrait，并同步 Fig5/main 带亚群名称的流线图配色。若只重绘 phase portrait，使用 --phase-only。共享配色表与 05、06、08 以及可选的 09 CellChat 绘图入口一致。修改前脚本和被替换的旧 QC 图在 history/2026-11-09_final_figure_layout/before。已检查脚本语法，待重绘后验图。


## 小鼠配对面板和样本级附图

04、05 的样本级诊断和组成图输出到各自 supplement，L/H 拆分 UMAP 仍输出 main。06 同时将四个 IF 候选基因的 L/H 配对 UMAP 输出到 Fig6/main。四张配对图和既有合并图使用同一二次注释 UMAP，配对图每个基因的两组共用色标。

在 PowerShell 重绘 Fig4D 六样本组成和 Fig5 候选配对图：

```powershell
& "D:/Desktop/water/AROH_thesis_archive/.runtime/velocity_py312/Scripts/python.exe" "D:/Desktop/water/AROH_thesis_archive/code/05_plotting/15_plot_paired_mouse_panels.py"
```
