args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
root <- args[1]
out <- args[2]
invisible(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"))
archive <- file.path(root,"AROH_thesis_archive")
tabs <- file.path(out,"tables")
inputs <- file.path(out,"inputs")
logs <- file.path(out,"logs")
dump <- function(x,name) write.csv(x,file.path(tabs,paste0(name,".csv")),row.names=FALSE,na="")
read <- function(p) read.csv(p, check.names=FALSE, stringsAsFactors=FALSE, na.strings=c("", "NA"))
suppressPackageStartupMessages({library(Seurat); library(fgsea); library(Matrix)})
source(file.path(archive,"code/00_shared/publication_plot_style.R"))
mouse_rds <- file.path(root,"01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds")
old_rds <- file.path(root,"02.progress/02.projection_to_scRNA_AddModuleScore_clean/05.mouse_T2_HF_related_supplement/rds/mouse_T2_HF_related_with_AddModuleScore.rds")
obj <- readRDS(mouse_rds)
meta <- obj[[]]
old <- readRDS(old_rds)
old_meta <- old[[]]
same_cells <- setequal(rownames(meta), rownames(old_meta))
stopifnot(nrow(meta)==6026L, !anyDuplicated(rownames(meta)))
align <- match(rownames(meta),rownames(old_meta))
u <- Embeddings(obj,"hf_umap")
uo <- Embeddings(old,"hf_umap")
features_current <- rownames(obj[["RNA"]])
features_old <- rownames(old[["RNA"]])
# Compare the sparse RNA layer itself and not only cell names/dimensions.
x <- LayerData(obj,assay="RNA",layer="data")
y <- LayerData(old,assay="RNA",layer="data")
same_RNA <- isTRUE(all.equal(x,y, tolerance=0,check.attributes=TRUE))
equal_metadata <- function(name) same_cells && identical(as.character(meta[[name]]),as.character(old_meta[[name]][align]))
audit <- data.frame(check=c("cell_sets","cell_order","RNA_features","RNA_data_exact","hf_umap_values","hf_umap_matrix_attributes",
   "hf_subcluster","hf_lineage_final","hf_subtype_label","sample_id","condition"),
  same=c(same_cells, identical(rownames(meta),rownames(old_meta)), identical(features_current,features_old),same_RNA,
   same_cells && identical(as.numeric(u),as.numeric(uo[rownames(u),,drop=FALSE])),
   same_cells && identical(attributes(u),attributes(uo[rownames(u),,drop=FALSE])),
   vapply(c("hf_subcluster","hf_lineage_final","hf_subtype_label","sample_id","condition"),equal_metadata,logical(1))))
dump(audit,"history_RDS_comparison")
dump(as.data.frame(table(current=meta$hf_subtype_label, historical=old_meta$hf_lineage_final[align])),"history_label_crosswalk")
rm(old,old_meta,x,y); invisible(gc())
# Preserve final labels; standardize only the spelling used in the manuscript.
group_levels <- c("ORS B1","ORS B2","ORS SB/HFSC","uHF","uCP","mCP","S100a8+CP","IRS/CX","Unknown","SG")
label <- as.character(meta$hf_subtype_label)
label[tolower(label) %in% c("unknow","unknown")] <- "Unknown"
annotation <- read(file.path(archive,"inputs/manual_annotations/T2_HF_secondary.csv"))
final_label <- apply(annotation[c("hf_subtype_label","hf_subtype_final","hf_lineage_final")],1,function(v) v[which(!is.na(v)&nzchar(v))[1]])
final_label[tolower(final_label) %in% c("unknow","unknown")] <- "Unknown"
stat_label <- final_label[match(as.character(meta$hf_subcluster),as.character(annotation$hf_subcluster))]
stopifnot(identical(unname(stat_label),label),setequal(label,group_levels))
sample <- as.character(meta$sample_id)
stopifnot(setequal(sample,c("M-1","M-2","M-3","X-1","X-2","X-3")),
          all(substr(sample,1,1)==as.character(meta$condition)))
pair <- as.integer(sub("^.-","",sample))
cond <- ifelse(as.character(meta$condition)=="M","H","L")
sample_label <- paste0(cond,pair)

goat_names <- read.delim(file.path(archive,"inputs/bulk/Capra_hircus_ARS1_release115_EnsemblID_to_symbol.tsv"),
                        quote="",stringsAsFactors=FALSE,check.names=FALSE)
bio <- read.delim(file.path(inputs,"ensembl115_goat_mouse_biomart.tsv"),
                  check.names=FALSE,quote="",stringsAsFactors=FALSE, na.strings="")
stopifnot(ncol(bio)==6L, nrow(bio)>20000L)
names(bio) <- c("goat_ensembl_id","goat_ensembl_symbol","mouse_ensembl_id","mouse_symbol","homology_type","orthology_confidence")
bio <- unique(bio)
goat_lookup <- split(goat_names$Ensembl_ID,goat_names$Gene.symbol)
biomart_lookup <- split(bio$goat_ensembl_id,bio$goat_ensembl_symbol)
bio_by_id <- split(seq_len(nrow(bio)),bio$goat_ensembl_id)
orth <- subset(bio,homology_type=="ortholog_one2one" & !is.na(mouse_ensembl_id))
stopifnot(all(grepl("^ENSCHIG",orth$goat_ensembl_id)), all(grepl("^ENSMUSG",orth$mouse_ensembl_id)))
one_id <- function(x) !duplicated(x) & !duplicated(x,fromLast=TRUE)
strict <- orth[one_id(orth$goat_ensembl_id) & one_id(orth$mouse_ensembl_id),]
has_symbol <- !is.na(strict$mouse_symbol) & nzchar(strict$mouse_symbol)
mouse_alias_ambiguous <- names(which(vapply(split(bio$mouse_ensembl_id,bio$mouse_symbol),function(x)
  length(unique(x[!is.na(x)])),integer(1))>1L))
universe <- strict[has_symbol & !strict$mouse_symbol %in% mouse_alias_ambiguous,]
stopifnot(!anyDuplicated(universe$mouse_symbol))
dump(transform(universe,present_mouse_RNA=mouse_symbol %in% features_current),"ensembl115_one_to_one_gene_space")
message("BioMart rows: ",nrow(bio)," 1:1 pairs: ",nrow(orth)," uniquely named 1:1 pairs: ",nrow(universe))
def <- read(file.path(archive,"figures/Fig2/source_data/selected_14_programs_top50_top100.csv"))
programs <- unique(def$prefix)
program_labels <- setNames(def$label[match(programs,def$prefix)],programs)
stopifnot(length(programs)==7L,nrow(def)==14L)
set_dir <- file.path(archive,"inputs/projection/gene_sets")
map_gene <- function(gene) {
  ids <- if (grepl("^ENSCHIG[0-9]+(\\.[0-9]+)?$",gene)) sub("\\.[0-9]+$","",gene) else {
    unique(c(goat_lookup[[gene]],biomart_lookup[[gene]]))
  }
  ids <- ids[!is.na(ids)&nzchar(ids)]
  found_id <- if (length(ids)) paste(ids,collapse=";") else NA_character_
  row <- data.frame(goat_input_gene=gene,goat_ensembl_id=found_id,mouse_ensembl_id=NA_character_,
    mouse_symbol=NA_character_,homology_type=NA_character_,orthology_confidence=NA_integer_,
    status="unmatched",reason=NA_character_)
  if (!length(ids)) { row$reason <- "goat_symbol_not_found_in_release115"; return(row) }
  if (length(ids)!=1L) { row$reason <- "ambiguous_goat_symbol"; return(row) }
  hits <- bio[bio_by_id[[ids]],,drop=FALSE]
  row$homology_type <- paste(unique(hits$homology_type[!is.na(hits$homology_type)]),collapse=";")
  row$mouse_ensembl_id <- paste(unique(hits$mouse_ensembl_id[!is.na(hits$mouse_ensembl_id)]),collapse=";")
  row$mouse_symbol <- paste(unique(hits$mouse_symbol[!is.na(hits$mouse_symbol)]),collapse=";")
  if (!nrow(hits)) { row$reason <- "goat_id_absent_from_compara_export";return(row) }
  if (!any(!is.na(hits$mouse_ensembl_id))) { row$reason <- "no_mouse_ortholog_reported"; return(row) }
  if (!any(hits$homology_type=="ortholog_one2one",na.rm=TRUE)) {row$reason <- "no_one_to_one_mouse_ortholog";return(row)}
  chosen <- strict[match(ids,strict$goat_ensembl_id),]
  if (is.na(chosen$goat_ensembl_id)) {row$reason <- "non_unique_one_to_one_pair";return(row)}
  row$mouse_ensembl_id <- chosen$mouse_ensembl_id
  row$mouse_symbol <- chosen$mouse_symbol
  row$homology_type <- chosen$homology_type
  row$orthology_confidence <- chosen$orthology_confidence
  if (is.na(chosen$mouse_symbol) || !nzchar(chosen$mouse_symbol)) {row$reason <- "mouse_ortholog_symbol_missing";return(row)}
  if (chosen$mouse_symbol %in% mouse_alias_ambiguous) {row$reason <- "ambiguous_mouse_symbol";return(row)}
  row$status <- "one_to_one"
  row$reason <- if (row$mouse_symbol %in% features_current) "present_in_mouse_RNA" else "mouse_ortholog_absent_from_RNA"
  row
}
map <- do.call(rbind,lapply(seq_len(nrow(def)),function(i){
  program <- def[i,]
  f <- read.delim(file.path(set_dir,paste0(program$program_id,".tsv")),check.names=FALSE, stringsAsFactors=FALSE)
  stopifnot(nrow(f)==program$top_n, identical(as.integer(f$rank),seq_len(program$top_n)))
  cbind(data.frame(prefix=program$prefix,gene_set=program$label,top_n=program$top_n,goat_rank=f$rank),
        do.call(rbind,lapply(f$gene,map_gene)))
}))
map$in_mouse_RNA <- map$status=="one_to_one" & map$mouse_symbol %in% features_current
map$used_in_mouse_AMS <- FALSE
mapping_summaries <- vector("list",nrow(def))
score <- matrix(NA_real_,nrow(meta),nrow(def),dimnames=list(rownames(meta),paste(def$prefix,def$top_n,sep="__")))
# Mirror goat: verify LogNormalize layer and use all RNA features as the expression-matched background pool.
data_pre <- LayerData(obj,assay="RNA",layer="data")
obj <- paper_use_existing_data(obj,assay="RNA")
norm <- LayerData(obj,assay="RNA",layer="data")
cat("RNA normalized layer identical to saved layer: ", isTRUE(all.equal(norm,data_pre,tolerance=0)),
    "\nRNA pool features: ",nrow(norm),"\n",file=file.path(logs,"score_parameters.txt"))
rm(norm,data_pre)
DefaultAssay(obj) <- "RNA"
for (i in seq_len(nrow(def))) {
  use <- which(map$prefix==def$prefix[i] & map$top_n==def$top_n[i])
  rows <- use[map$in_mouse_RNA[use]]
  rows <- rows[!duplicated(map$mouse_symbol[rows])]
  map$used_in_mouse_AMS[rows] <- TRUE
  if(length(rows)>=5L) {
    obj <- Seurat::AddModuleScore(obj,features=list(map$mouse_symbol[rows]),
      pool=features_current, assay="RNA", slot="data", nbin=24L, ctrl=100L,
      seed=37L, search=FALSE,name="crossSpeciesScore")
    score[,i] <- obj$crossSpeciesScore1
    obj$crossSpeciesScore1 <- NULL
  }
  mapped <- unique(map$mouse_ensembl_id[use][map$status[use]=="one_to_one"])
  mapping_summaries[[i]] <- data.frame(prefix=def$prefix[i],gene_set=def$label[i],top_n=def$top_n[i],
    input_members=length(use),one_to_one_members=length(mapped),RNA_members=length(rows),goat_RNA_members=def$n_genes_matched[i],
    one_to_one_fraction=length(mapped)/length(use),mouse_RNA_fraction=length(rows)/length(use),
    module_score_status=ifelse(length(rows)>=5,"scored","below_5_RNA_members"))
}
map_summary <- do.call(rbind,mapping_summaries)
dump(map,"gene_set_member_orthology")
dump(map_summary,"gene_set_orthology_and_RNA_match_summary")
rm(obj); invisible(gc())
stats <- function(v) c(mean=if(length(v)&&any(is.finite(v))) mean(v,na.rm=TRUE) else NA_real_,
  median=if(length(v)&&any(is.finite(v))) median(v,na.rm=TRUE) else NA_real_,
  q25=if(length(v)&&any(is.finite(v))) unname(quantile(v,.25,na.rm=TRUE)) else NA_real_,
  q75=if(length(v)&&any(is.finite(v))) unname(quantile(v,.75,na.rm=TRUE)) else NA_real_)
combos <- expand.grid(cell_type=group_levels,sample=c("L1","H1","L2","H2","L3","H3"),stringsAsFactors=FALSE)
tmp <- lapply(seq_len(nrow(def)),function(i) {
  key <- data.frame(prefix=def$prefix[i],gene_set=def$label[i],top_n=def$top_n[i],RNA_members=map_summary$RNA_members[i])
  cells <- cbind(key,data.frame(cell_id=rownames(meta),cell_type=label,sample=sample_label,recipient_pair=pair,condition=cond,score=score[,i]))
  summary <- do.call(rbind,lapply(group_levels,function(g){
    ix <- label==g
    cbind(key,data.frame(cell_type=g,n_cells=sum(ix),as.list(stats(score[ix,i]))))
  }))
  samples <- do.call(rbind,lapply(seq_len(nrow(combos)),function(j){
    cc <- combos[j,];ix <- label==cc$cell_type & sample_label==cc$sample
    cbind(key,cc,data.frame(recipient_pair=as.integer(sub("^.","",cc$sample)),condition=substr(cc$sample,1,1),
      n_cells=sum(ix),coverage=if(sum(ix)==0) "absent" else if(sum(ix)<10) "below_10_cells" else "at_least_10_cells",
      as.list(stats(score[ix,i]))))
  }))
  list(cells=cells,summary=summary,samples=samples)
})
bind <- function(k) do.call(rbind,lapply(tmp,function(x)x[[k]]))
all_cells <- bind("cells"); groups <- bind("summary"); samples <- bind("samples")
groups$within_gene_set_z <- ave(groups$mean,interaction(groups$prefix,groups$top_n),
  FUN=function(x) if(all(is.finite(x)) && sd(x)>0) as.numeric(scale(x)) else rep(NA_real_,length(x)))
stopifnot(nrow(groups)==140L,nrow(samples)==840L)
dump(all_cells,"mouse_cell_module_scores")
dump(groups,"mouse_subtype_module_summary")
dump(samples,"mouse_sample_subtype_module_summary")
print(map_summary[map_summary$top_n==50,c("gene_set","one_to_one_members","RNA_members")],row.names=FALSE)
# Preserve the original goat summaries; compare ordinal distributions only.
goat <- read(file.path(archive,"figures/Fig2/source_data/goat_celltype_program_scores_current.csv"))
stopifnot(nrow(goat)==140L,setequal(def$prefix,goat$prefix))
goat$within_atlas_rank <- ave(-goat$mean_score,interaction(goat$prefix,goat$top_n),FUN=rank)
groups$within_atlas_rank <- ave(-groups$mean,interaction(groups$prefix,groups$top_n),FUN=function(x) rank(x,na.last="keep"))
comparison <- rbind(data.frame(species="goat",goat[c("prefix","label","top_n","group","within_atlas_rank")]) |>
  setNames(c("species","prefix","gene_set","top_n","cell_type","within_atlas_rank")),
  data.frame(species="mouse",groups[c("prefix","gene_set","top_n","cell_type","within_atlas_rank")]))
dump(comparison,"goat_mouse_within_atlas_score_ranks")
dump(do.call(rbind,lapply(programs,function(n) {
  x <- groups[groups$prefix==n,]
  a <- x[x$top_n==50,]
  b <- x[x$top_n==100,]
  stopifnot(identical(a$cell_type,b$cell_type))
  data.frame(prefix=n,mouse_top50_peak=a$cell_type[which.max(a$mean)],mouse_top100_peak=b$cell_type[which.max(b$mean)],
    mouse_spearman=cor(a$mean,b$mean,method="spearman"),
    goat_top50_peak=goat$group[goat$prefix==n&goat$top_n==50&goat$within_atlas_rank==1],
    goat_top100_peak=goat$group[goat$prefix==n&goat$top_n==100&goat$within_atlas_rank==1])
})),"module_size_and_peak_comparison")

deg_dir <- file.path(archive,"results/mouse_T2/analysis/05b_pseudobulk_DESeq2_HF_subtypes")
deg <- read(file.path(deg_dir,"05b_pseudobulk_HF_all_DESeq2_results_M_vs_X.csv"))
eligible <- c("ORS B1","ORS B2","ORS SB/HFSC","uHF","uCP","S100a8+CP")
stopifnot(setequal(deg$celltype,eligible),all(deg$contrast=="M_vs_X"), all(deg$lfc_definition=="log2(M/X)"))
valid <- with(deg,is.finite(stat)&is.finite(log2FoldChange))
stopifnot(all(sign(deg$stat[valid])==sign(deg$log2FoldChange[valid])))
sig <- with(deg, !is.na(padj)&padj<0.05&abs(log2FoldChange)>=0.5)
stopifnot(sum(sig)==138L, sum(sig&deg$celltype=="ORS B2")==65L,
  sum(sig&deg$celltype=="ORS B1"&deg$gene=="Il11ra1"&deg$log2FoldChange>0)==1L,
  sum(sig&deg$celltype=="ORS B2"&deg$gene=="Nr4a1"&deg$log2FoldChange<0)==1L)
dump(deg[sig&((deg$celltype=="ORS B1"&deg$gene=="Il11ra1")|(deg$celltype=="ORS B2"&deg$gene=="Nr4a1")),],"frozen_DEG_candidate_check")
ranks <- list()
rankaudit <- list()
result <- list()
gsea_warnings <- character()
set.seed(37L)
for (g in eligible) {
  all <- deg[deg$celltype==g,]
  ok <- all[is.finite(all$stat) & !is.na(all$gene) & nzchar(all$gene),]
  dupe <- ok$gene[duplicated(ok$gene)]
  ok <- ok[!ok$gene %in% dupe,]
  same <- ok[ok$gene %in% universe$mouse_symbol,]
  same <- same[order(-same$stat,same$gene, method="radix"),]
  ranks[[g]] <- setNames(same$stat,same$gene)
  rankaudit[[g]] <- data.frame(cell_type=g,all_rows=nrow(all),finite_wald=nrow(ok)+sum(all$gene %in% dupe & is.finite(all$stat)),
    excluded_duplicate_rows=sum(all$gene %in% dupe & is.finite(all$stat)),unique_finite_wald=nrow(ok),
    one_to_one_ranked=nrow(same),tie_entries=sum(duplicated(same$stat)),positive=sum(same$stat>0),negative=sum(same$stat<0))
  for (n in c(50L,100L)) {
    paths <- setNames(lapply(programs,function(p) unique(map$mouse_symbol[map$top_n==n & map$prefix==p & map$status=="one_to_one"])),programs)
    included <- lapply(paths,intersect,y=names(ranks[[g]]))
    sizes <- lengths(included)
    usable <- sizes>=15L & sizes<=500L
    tab <- data.frame(top_n=n,cell_type=g,prefix=programs,gene_set=unname(program_labels[programs]),
      ranked_genes=length(ranks[[g]]),effective_members=unname(sizes),
      status=ifelse(usable,"testable",ifelse(sizes<15,"below_minSize_15","above_maxSize_500")),
      ES=NA_real_,NES=NA_real_,p_value=NA_real_,FDR_global=NA_real_,log2err=NA_real_,leading_edge=NA_character_)
    if(any(usable)) {
      fg <- withCallingHandlers(fgsea::fgseaMultilevel(pathways=included[usable],stats=ranks[[g]],
        minSize=15L,maxSize=500L,eps=0,nproc=1,gseaParam=1,scoreType="std"),
        warning=function(w){gsea_warnings <<- c(gsea_warnings,paste(g,n,conditionMessage(w)));invokeRestart("muffleWarning")})
      j <- match(fg$pathway,tab$prefix)
      tab$ES[j] <- fg$ES; tab$NES[j] <- fg$NES; tab$p_value[j] <- fg$pval;tab$log2err[j] <- fg$log2err
      tab$leading_edge[j] <- vapply(fg$leadingEdge,paste,collapse=";",character(1))
      tab$status[j] <- ifelse(is.finite(fg$pval),"tested","fgsea_no_finite_p")
      stopifnot(all(fg$size==tab$effective_members[j]))
    }
    result[[paste(g,n)]] <- tab
  }
}
res <- do.call(rbind,result)
for (n in c(50L,100L)) {
  j <- which(res$top_n==n & res$status=="tested")
  res$FDR_global[j] <- p.adjust(res$p_value[j],method="BH")
}
stopifnot(nrow(res)==84L, sum(is.finite(res$p_value))==sum(res$status=="tested"))
res$direction <- ifelse(is.na(res$NES),NA,ifelse(res$NES>0,"H_up_end","L_up_end"))
dump(res,"GSEA_fgseaMultilevel_all")
dump(do.call(rbind,rankaudit),"GSEA_rank_universe_audit")
dump(do.call(rbind,lapply(names(ranks),function(g) data.frame(cell_type=g,gene=names(ranks[[g]]),Wald_statistic=unname(ranks[[g]])))),"GSEA_rank_vectors")
columns <- c("cell_type","prefix","gene_set","effective_members","status","NES","p_value","FDR_global","direction")
stability <- merge(res[res$top_n==50,columns],res[res$top_n==100,columns],
  by=c("cell_type","prefix","gene_set"),suffixes=c("_top50","_top100"))
stability$same_direction <- with(stability,ifelse(status_top50=="tested"&status_top100=="tested",direction_top50==direction_top100,NA))
stability$both_FDR_lt_0_05 <- with(stability,ifelse(status_top50=="tested"&status_top100=="tested",FDR_global_top50<.05&FDR_global_top100<.05,NA))
dump(stability,"GSEA_top50_top100_stability")
writeLines(gsea_warnings,file.path(logs,"fgsea_warnings.txt"))
saveRDS(list(ranks=ranks,map=map),file.path(out,"inputs/GSEA_curve_inputs.rds"))
writeLines(capture.output(sessionInfo()),file.path(logs,"R_sessionInfo.txt"))
print(with(res,table(top_n,status)))
print(res[res$top_n==50 & res$status=="tested",][order(res$p_value[res$top_n==50 & res$status=="tested"]),][1:8,
 c("gene_set","cell_type","effective_members","NES","p_value","FDR_global")],row.names=FALSE)
