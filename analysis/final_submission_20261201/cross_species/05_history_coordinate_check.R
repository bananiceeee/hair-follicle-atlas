library(Seurat)
r <- "D:/Desktop/water/"
a <- readRDS(paste0(r,"01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds"))
z <- readRDS(paste0(r,"02.progress/02.projection_to_scRNA_AddModuleScore_clean/05.mouse_T2_HF_related_supplement/rds/mouse_T2_HF_related_with_AddModuleScore.rds"))
u <- Embeddings(a,"hf_umap")
v <- Embeddings(z,"hf_umap")[rownames(u),,drop=FALSE]
print(all.equal(unname(u),unname(v),tolerance=1e-10))
print(max(abs(u-v)))
print(sum(u!=v))
print(max(abs(Embeddings(a,"umap") - Embeddings(z,"umap")[colnames(a),,drop=FALSE])))
