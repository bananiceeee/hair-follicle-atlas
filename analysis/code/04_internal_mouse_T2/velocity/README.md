# 自测小鼠RNA velocity：当前本地入口

当前脚本：12_refresh_velocity_current_annotation.py。2026-11-08已经在本地实际运行成功。
它读取保存的scVelo结果，按最新手填CSV更新注释、输出对象、汇总及图件；不重复拟合。

## 输入

- 注释唯一入口：D:/Desktop/water/AROH_thesis_archive/inputs/manual_annotations/T2_HF_secondary.csv。
- CSV按hf_subtype_label → hf_subtype_final → hf_lineage_final依次取首个非空名称，与R注释应用的规则一致。
- 单细胞到hf_subcluster的对应：results/annotation_review_2026-11-08/02_mouse_secondary_metadata_snapshot.csv，来自现有04c RDS。
- 已计算的velocity对象：results/mouse_T2/velocity/h5ad/T2_HF_core_velocity_complete.h5ad。
- 坐标还与本地T2_HF_scvelo_hf_umap.tsv逐细胞核对。

## 以后怎么运行

PowerShell执行本目录run_refresh_velocity.ps1；它自动调用独立环境，不要求激活conda。
或直接执行：

```powershell
& 'D:/Desktop/water/AROH_thesis_archive/.runtime/velocity_py312/Scripts/python.exe' 'D:/Desktop/water/AROH_thesis_archive/code/04_internal_mouse_T2/velocity/12_refresh_velocity_current_annotation.py'
```

仅名字变动可直接刷新。如果更改细胞保留范围，脚本会停止，不会悄悄复用不匹配的拟合。
如重新聚类改变了cell→cluster关系，必须先从最新Seurat对象更新细胞映射，不能只改CSV。
依赖清单requirements_velocity_plot.txt；实际环境完整版本requirements_velocity_plot.lock.txt。环境.runtime不应作为代码提交。

## 当前输出

- 图：D:/Desktop/water/AROH_thesis_archive/figures/Fig5/supplement/02_velocity_pending，19组PDF＋PNG。
- 新对象：D:/Desktop/water/AROH_thesis_archive/results/mouse_T2/velocity/h5ad/T2_HF_core_velocity_current_annotation.h5ad。
- 新注释下的完整数值表：results/mouse_T2/velocity/tables_current_annotation。
- 关键汇总：figures/Fig5/source_data/velocity。
- 旧图和旧说明备份：history/2026-11-08_velocity_onplot_labels/before。

ORS B1=1383细胞，ORS B2=601细胞；合计1984，与旧ORS B完全对应。全部5645个core细胞及2001个候选基因保留。
已验证48项数值指纹：矩阵、坐标、保存的速度及图、拟合参数、latent time未变。未重新运行neighbors/PCA/UMAP、velocity、recover_dynamics或terminal_states。
散点600 dpi栅格、文字图例为矢量；单张UMAP/流线图150×120 mm，多panel图宽175 mm。新增Krt16、Barx2相图，直接用原来已经拟合的参数。
root_cells仍全部为0；改名字不解决根状态问题。当前结果仍作探索性附图候选。

## 历史来源

08_run_T2_HF_scvelo_complete_v4.py是原服务器实际计算来源，保留Linux路径及旧合并ORS B筛选逻辑，不作为本地绘图入口。
06/07 Python和各shell保留以追溯原始spliced/unspliced准备过程。10是收集工具；11是初审阶段旧冻结表汇总工具；日常更新只运行12。


## 当前绘图风格与共享配色

已恢复在亚群区域直接标注名称（7 pt黑字、白描边），取消亚群流线图右侧图例，B1/B2独立标注。PDF文字前景保留可编辑Text，不只是轮廓。
标题8 pt加粗、坐标标注6 pt；恢复左下角UMAP轴箭头，与R的publication_plot_style.R一致。散点不透明，点层600 dpi，其余对象矢量。
唯一亚群配色来源：D:/Desktop/water/AROH_thesis_archive/inputs/manual_annotations/T2_HF_celltype_colors.csv。
其10类颜色由R grDevices::hcl.colors(10, palette="Dark 3")按当前二次注释因子顺序生成，Python velocity只按名称取其中8类，不按8类重新生成色板。
R绘图入口code/05_plotting/05_plot_T2_secondary.R也读取同一CSV，因此现有二次注释UMAP颜色不变，后续两边保持一致。
生成颜色表的base R工具code/00_shared/export_HF_celltype_palette.R不读Seurat RDS、不运行单细胞分析。
