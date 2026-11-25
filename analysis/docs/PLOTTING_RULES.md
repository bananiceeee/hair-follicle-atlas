# 当前绘图规范

默认同名PDF和600 dpi PNG；UMAP只栅格化点层，保留文字、坐标、图例为矢量。
主图总宽小于180 mm，正文7 pt，图例6 pt，面板字母10 pt，色标宽5 mm。
实际绘图实现统一在code/05_plotting；正式marker统一在code/00_shared/annotation_plot_contract.R，正文及cluster核对附图共享panel。
figures/FigN/main直接放正文候选图；supplement放附图候选，历史大panel有独立编号子文件夹；图源表放source_data。
投稿综合Excel放tables；editable和旧submission已移history，不再作为活动输出目录。
逐个重绘说明见code/05_plotting/README.md。
