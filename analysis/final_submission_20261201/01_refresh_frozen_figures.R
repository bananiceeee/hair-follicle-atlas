args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
root <- args[1]
out <- args[2]
archive <- file.path(root, "AROH_thesis_archive")
cross <- file.path(archive, "cross_species_orthology_2026-12-01")
src <- file.path(out, "06_source_data")
suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(Matrix); library(fgsea)})
read <- function(path) read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
write <- function(x, n) write.csv(x, file.path(src, paste0(n, ".csv")), row.names = FALSE, na = "")
asset_dir <- function(fig) file.path(out, if (startsWith(fig, "FigS")) "03_supplementary_figures" else "02_main_figures", fig)
save <- function(p, fig, name, w, h) {
  dir.create(asset_dir(fig), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(asset_dir(fig), paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", device = cairo_pdf, bg = "white")
}
theme_set(theme_classic(base_size = 7) + theme(legend.text = element_text(size = 6),
  legend.title = element_text(size = 6), plot.title = element_text(size = 8, face = "bold")))

# Reuse the stored score columns, coordinates, and both frozen annotation levels.
old <- read(file.path(root, "01.data/public/SingleCell_Skin/results/annotation_custom/04_GSE182474_final_annotation_table_used.csv"))
ann <- old
ann$prior_label <- old[["Cell type"]]
ann$prior_subtype <- trimws(old[["Cell subtype"]])
ann[["Cell type"]][ann$cluster == 3] <- "ORS/CP 1"
ann[["Cell type"]][ann$cluster %in% c(4, 8)] <- "ORS/CP 2"
ann[["Cell subtype"]][ann$cluster %in% c(3, 4, 8)] <- ann[["Cell type"]][ann$cluster %in% c(3, 4, 8)]
proj <- file.path(root, "02.progress/02.projection_to_scRNA_AddModuleScore_clean/01.goat_skin")
object <- readRDS(file.path(proj, "rds/goat_skin_with_AddModuleScore.rds"))
meta <- object[[]]
cluster <- as.character(meta$seurat_clusters)
group <- ann[["Cell type"]][match(cluster, ann$cluster)]
ann$n_cells <- as.integer(table(factor(cluster, levels = ann$cluster)))
stopifnot(nrow(meta) == 13051, length(unique(group)) == 11L,
          sum(ann$n_cells[ann$cluster %in% c(3,4,8)]) == 3336L)
write(ann, "goat_annotation")
matching <- read(file.path(proj, "results/goat_skin_program_matching_summary.csv"))
mouse <- read(file.path(cross, "tables/mouse_subtype_module_summary.csv"))
prefix <- unique(mouse$prefix)
programs <- unique(mouse$gene_set)
matching$prefix <- sub("_top(50|100)(_by_absMM_symbol|_symbol)?$", "", matching$program_id)
matching$label <- programs[match(matching$prefix, prefix)]
selected <- subset(matching, prefix %in% unique(mouse$prefix) & top_n %in% c(50,100))
stopifnot(nrow(selected) == 14, all(selected$score_name %in% colnames(meta)))
source(file.path(archive, "code/00_shared/goat_projection_group_summary.R"))
gs <- goat_projection_group_summary(meta, selected, ann)
write(gs, "goat_group_scores")
orig <- ann
orig[["Cell type"]] <- paste0("c", orig$cluster)
cs <- goat_projection_group_summary(meta, selected, orig)
write(cs, "goat_original_cluster_scores")
batch <- if ("sample_id" %in% names(meta)) meta$sample_id else meta$batch
batch <- gsub("_", "-", batch, fixed = TRUE)
composition <- as.data.frame(table(sample = batch, cell_type = group), stringsAsFactors = FALSE)
composition$pct_cells <- 100 * composition$Freq / ave(composition$Freq, composition$sample, FUN = sum)
write(composition, "goat_sample_composition")
goat_ranks <- transform(gs, species = "Goat", cell_type = group, mean = mean_score)
mouse_ranks <- transform(mouse, species = "Mouse")
rank_cols <- c("species", "top_n", "prefix", "cell_type", "n_cells", "mean")
ranks <- rbind(goat_ranks[rank_cols], mouse_ranks[rank_cols])
ranks$gene_set <- programs[match(ranks$prefix, prefix)]
ranks$rank <- ave(-ranks$mean, ranks$species, ranks$prefix, ranks$top_n, FUN = function(v) rank(v, ties.method = "min"))
write(ranks, "cross_species_ranks")
stability <- merge(subset(gs, top_n == 50)[c("prefix","label","group","mean_score")],
                   subset(gs, top_n == 100)[c("prefix","group","mean_score")],
                   by = c("prefix","group"), suffixes = c("_top50","_top100"))
goat_size <- do.call(rbind, lapply(split(stability, stability$prefix), function(d) {
  data.frame(prefix = d$prefix[1], gene_set = d$label[1],
    spearman = cor(d$mean_score_top50,d$mean_score_top100,method="spearman"),
    peak_top50 = d$group[which.max(d$mean_score_top50)],
    peak_top100 = d$group[which.max(d$mean_score_top100)])
}))
write(goat_size, "goat_size_ranks")

# Preserve the original paired goat palette and black-outlined numbers.
palette <- c("IRS"="#A6CEE3","CX"="#1F78B4","Endothelial"="#B2DF8A","T-cell-like"="#33A02C",
 "ORS/CP 1"="#FDBF6F","Basal IFE"="#FF7F00","Suprabasal IFE"="#FB9A99","DS"="#E31A1C",
 "Mast cells"="#CAB2D6","ORS/CP 2"="#6A3D9A","TAC/Matrix-like"="#FFFF99")
goat_levels <- names(palette)
umap <- Embeddings(object, "umap")[rownames(meta), 1:2]
xy <- data.frame(x = umap[,1], y = umap[,2], group = factor(group, goat_levels), cluster, batch)
axes <- function(p) {
  xr <- range(xy$x); yr <- range(xy$y)
  xa <- xr[1]; ya <- yr[1]; dx <- .13 * diff(xr); dy <- .13 * diff(yr)
  arrow <- grid::arrow(length = grid::unit(1.5, "mm"), type = "open")
  p + annotate("segment", x=xa,xend=xa+dx,y=ya,yend=ya,arrow=arrow,linewidth=.35) +
    annotate("segment", x=xa,xend=xa,y=ya,yend=ya+dy,arrow=arrow,linewidth=.35) +
    annotate("text",x=xa+dx/2,y=ya-.035*diff(yr),label="UMAP_1",size=2.3) +
    annotate("text",x=xa-.04*diff(xr),y=ya+dy/2,label="UMAP_2",angle=90,size=2.3) +
    coord_equal(clip="off") + theme_void(base_size=7) +
    theme(plot.margin=margin(6,5,6,6),legend.title=element_text(size=6),legend.text=element_text(size=6))
}
centers <- aggregate(cbind(x,y) ~ group, xy, median)
centers$id <- match(centers$group, goat_levels)
lab <- setNames(sprintf("%d. %s (%d)", seq_along(palette), goat_levels, as.integer(table(xy$group))),goat_levels)
set.seed(37)
draw <- xy[sample.int(nrow(xy)),]
p <- ggplot(draw,aes(x,y)) + geom_point(aes(colour=group),size=.42,stroke=0) +
  scale_colour_manual(values=palette,labels=lab,name="Cell type",
    guide=guide_legend(override.aes=list(size=2.5))) +
  shadowtext::geom_shadowtext(data=centers,aes(label=id),colour="white",bg.colour="black",bg.r=.17,size=2.9)
save(axes(p),"Fig5","C_goat_annotation_UMAP",155,115)
save(axes(ggplot(draw,aes(x,y,colour=batch))+geom_point(size=.42,stroke=0)+
  scale_colour_manual(values=c("#2878B5","#C6484C"),name="Sample")),"FigS4","A_goat_samples_UMAP",135,100)
orig_centers <- aggregate(cbind(x,y) ~ cluster, xy, median)
save(axes(ggplot(draw,aes(x,y))+geom_point(aes(colour=factor(cluster)),size=.42,stroke=0)+
  scale_colour_manual(values=setNames(grDevices::hcl.colors(13,"Dynamic"),as.character(0:12)),name="Cluster")+
  shadowtext::geom_shadowtext(data=orig_centers,aes(label=paste0("c",cluster)),colour="white",
    bg.colour="black",bg.r=.17,size=2.7)),"FigS4","B_goat_original_clusters_UMAP",132,100)
composition$cell_type <- factor(composition$cell_type,goat_levels)
save(ggplot(composition,aes(sample,pct_cells,fill=cell_type))+geom_col(width=.65)+
  scale_fill_manual(values=palette,name="Cell type")+labs(x=NULL,y="Cells (%)"),
  "FigS4","C_goat_sample_composition",125,81)

source(file.path(archive, "code/00_shared/annotation_plot_contract.R"))
panels <- paper_marker_panels("goat")
panels[["ORS"]] <- c("BARX2","SOX9","KRT19","KRT79","KRT6A","CST6","CNFN","CDSN")
expr <- LayerData(object,assay="RNA",layer="data")
markers <- intersect(unique(unlist(panels)),rownames(expr))
write(data.frame(marker=unique(unlist(panels)),available=unique(unlist(panels)) %in% markers),"goat_marker_availability")
summary_expr <- function(genes, labels) {
  query <- genes[genes %in% rownames(expr)]
  x <- as.matrix(expr[query,rownames(meta)])
  do.call(rbind,lapply(sort(unique(labels)),function(g) {
    y <- x[,labels==g,drop=FALSE]
    data.frame(cell_type=g, gene=query,n_cells=ncol(y),pct_expressed=100*rowMeans(y>0),
      mean_linear= rowMeans(expm1(y)), mean_log=rowMeans(y))
  }))
}
mark <- summary_expr(markers,group)
mark_cluster <- summary_expr(markers,paste0("c",cluster," | ",group))
dot_scale <- function(x) {
  x$scaled_average_expression <- ave(log1p(x$mean_linear),x$gene,FUN=function(v) as.numeric(scale(v)))
  x
}
mark <- dot_scale(mark)
mark_cluster <- dot_scale(mark_cluster)
write(mark,"goat_marker_expression")
write(mark_cluster,"goat_marker_expression_by_cluster")
dot <- function(d,genes,levels) {
  d$gene <- factor(d$gene,genes)
  d$cell_type <- factor(d$cell_type,rev(levels))
  ggplot(d,aes(gene,cell_type))+
    geom_tile(fill="white",colour="#E2E2E2",linewidth=.14)+
    geom_point(aes(size=pct_expressed,colour=scaled_average_expression))+
    scale_size_area(max_size=2.7,limits=c(0,100),breaks=c(25,50,75,100),name="Cells detected (%)")+
    scale_colour_gradientn(colours=c("#5E4FA2","#3288BD","#66C2A5","#ABDDA4","#FFFFBF","#FDAE61","#F46D43","#9E0142"),
      limits=c(-2,2),oob=scales::squish,name="Scaled mean",guide=guide_colourbar(display="rectangles"))+
    labs(x=NULL,y=NULL)+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,face="italic"),
      axis.ticks=element_blank(),axis.line=element_blank())
}
save(dot(mark,markers,goat_levels),"Fig5","D_goat_marker_DotPlot",175,99)
cluster_levels <- paste0("c",ann$cluster," | ",ann[["Cell type"]])
save(dot(mark_cluster,markers,cluster_levels),"FigS4","G_goat_original_cluster_markers",175,109)
feature <- function(v, name, label, bounds=NULL) {
  d <- xy
  d$value <- v
  d <- d[order(d$value),]
  br <- if (is.null(bounds)) range(v) else bounds
  ggplot(d,aes(x,y,colour=value))+geom_point(size=.41,stroke=0)+
    scale_colour_gradientn(colours=c("#E7E8E8","#426AA4","#FFF3C4","#F8A35A","#B9272E"),
      limits=br,oob=scales::squish,name=label,guide=guide_colourbar(display="rectangles",barheight=grid::unit(22,"mm")))+
    labs(title=name)
}
seeds <- c("ATP6V1B1","GJA1","GPRC5D")
seedvals <- as.matrix(expr[seeds,rownames(meta)])
write(data.frame(gene=seeds,pct_detected=100*rowMeans(seedvals>0),min=apply(seedvals,1,min),
  max=apply(seedvals,1,max),cap=apply(seedvals,1,function(v)quantile(v[v>0],.99,names=FALSE))),
  "goat_seed_expression")
for (i in seq_len(nrow(selected))) {
  s <- selected[i,]
  v <- meta[[s$score_name]]
  fig <- if (s$prefix=="GPRC5D_All" && s$top_n==50) "Fig5" else "FigS5"
  n <- if (fig=="Fig5") "F_GPRC5D_metagene_top50" else paste0(s$prefix,"_top",s$top_n,"_UMAP")
  p <- axes(feature(v,s$label,"Module score",quantile(v,c(.01,.99),names=FALSE)))+
    theme(plot.title=element_text(size=8,face="bold",hjust=.5))
  save(p,fig,n,106,98)
}
for (seed in seeds) {
  v <- seedvals[seed,]
  p <- axes(feature(v,seed,"RNA expression",c(0,quantile(v[v>0],.99,names=FALSE))))+
    theme(plot.title=element_text(size=8,face="italic",hjust=.5))
  save(p,if(seed=="GPRC5D") "Fig5" else "FigS5",paste0(if(seed=="GPRC5D") "E_" else "",seed,"_expression_UMAP"),106,98)
}
save(ggplot(stability,aes(mean_score_top50,mean_score_top100))+geom_abline(colour="grey64",linetype=2)+
  geom_point(size=1.45,colour="#477094")+facet_wrap(~label,ncol=4)+
  labs(x="Mean module score | top50",y="Mean module score | top100"),
  "FigS5","B_goat_top50_top100_sensitivity",173,103)
goat_ranks <- subset(ranks,species=="Goat")
save(ggplot(goat_ranks,aes(rank,cell_type))+geom_point(size=1.25,colour="#477094")+
  facet_grid(top_n~gene_set)+labs(x="Within-atlas rank",y=NULL)+
  theme(strip.text.x=element_text(size=5),axis.text.x=element_text(size=5)),
  "FigS5","C_goat_top50_top100_ranks",178,107)

# Reuse inferential outputs with unchanged statistics and make each curve a separate panel.
mouse_levels <- unique(mouse$cell_type)
tile_plot <- function(d,x_order,title,fill_name,limit) {
  d$cell_type <- factor(d$cell_type,x_order)
  d$gene_set <- factor(d$gene_set,rev(programs))
  d$contrast_text <- ifelse(abs(d$value)>.64*limit & !is.na(d$value),"white","#23303B")
  ggplot(d,aes(cell_type,gene_set,fill=value))+
    geom_tile(colour="white",linewidth=.35)+geom_text(aes(label=label,colour=contrast_text),size=2.1)+
    scale_colour_identity()+scale_fill_gradient2(low="#426CA5",mid="#F8F5EE",high="#AD3A3E",
      limits=c(-limit,limit),na.value="#DADADA",name=fill_name,guide=guide_colourbar(display="rectangles"))+
    labs(x=NULL,y=NULL,title=title)+theme(axis.text.x=element_text(angle=40,hjust=1),
      axis.line=element_blank(),axis.ticks=element_blank())
}
for (sp in c("Goat","Mouse")) {
  for (n in c(50,100)) {
    dd <- subset(ranks,species==sp & top_n==n)
    dd$value <- dd$mean
    dd$label <- sprintf("%.3f",dd$value)
    save(tile_plot(dd,if(sp=="Goat") goat_levels else mouse_levels,paste0(sp," | top",n),
        "Mean module score",max(abs(dd$value))),if(n==50) "Fig6" else if(sp=="Goat") "FigS5" else "FigS6",
        paste0(if(n==50) if(sp=="Goat") "A_" else "B_" else "",tolower(sp),"_top",n,"_mean_score"),163,87)
  }
}
gsea <- read(file.path(cross,"tables/GSEA_fgseaMultilevel_all.csv"))
eligible <- unique(gsea$cell_type)
for (n in c(50,100)) {
  dd <- subset(gsea,top_n==n)
  dd$value <- dd$NES
  dd$label <- ifelse(dd$status=="tested",sprintf("%+.2f%s",dd$NES,ifelse(dd$FDR_global<.05,"*","")),
                     paste0("NT (",dd$effective_members,")"))
  p <- tile_plot(dd,eligible,paste0("Preranked GSEA | top",n),"NES",max(abs(gsea$NES),na.rm=TRUE))+
    labs(caption="* global BH FDR < 0.05   |   NT: <15 effective members")
  save(p,if(n==50) "Fig6" else "FigS6",if(n==50) "C_top50_GSEA_NES" else "top100_GSEA_NES",156,87)
}
curve <- readRDS(file.path(cross,"inputs/GSEA_curve_inputs.rds"))
for (pair in list(c("ORS B2","ATP6V1B1_All","D_ATP6V1B1_ORS_B2"),c("uCP","CHDneg_WGCNAmagenta","E_CHD_negative_WGCNA_uCP"))) {
  row <- subset(gsea,top_n==50 & cell_type==pair[1] & prefix==pair[2])
  w <- curve$ranks[[pair[1]]]
  genes <- unique(subset(curve$map,top_n==50 & prefix==pair[2] & status=="one_to_one")$mouse_symbol)
  genes <- intersect(genes,names(w))
  stopifnot(length(genes)==row$effective_members)
  p <- plotEnrichment(genes,w)+theme_classic(base_size=7)+
    labs(title=paste(row$gene_set,row$cell_type,sep=" | "),x="Ranked genes (H-up to L-up)",
      y="Running enrichment score",subtitle=sprintf("NES %+.2f | global FDR %.3g | n = %d",row$NES,row$FDR_global,row$effective_members))
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom,"GeomLine"))
      p$layers[[i]]$aes_params$colour <- if (row$NES < 0) "#426CA5" else "#AD3A3E"
  }
  save(p,"Fig6",pair[3],95,64)
}

le_path <- file.path(cross,"leading_edge_ATP6V1B1")
le_de <- read(file.path(le_path,"mouse_ORS_B2_existing_DESeq2.csv"))
le_mouse <- subset(read(file.path(le_path,"atlas_expression.csv")),species=="Mouse")
le_goat <- summary_expr(le_de$goat_input_gene,group)
le_goat <- merge(expand.grid(cell_type=goat_levels,gene=le_de$goat_input_gene,stringsAsFactors=FALSE),
                 le_goat,all.x=TRUE,sort=FALSE)
le_goat$n_cells <- as.integer(table(xy$group)[le_goat$cell_type])
le_goat <- dot_scale(le_goat)
le_goat$species <- "Goat"
le_goat$mouse_symbol <- le_de$gene[match(le_goat$gene,le_de$goat_input_gene)]
write(le_goat,"leading_edge_goat_11_groups")
pd <- dot(subset(le_goat,!is.na(scaled_average_expression)),le_de$goat_input_gene,goat_levels)+
    scale_x_discrete(limits=le_de$goat_input_gene,labels=function(x)ifelse(x=="SPINK5","SPINK5*",x))+
    labs(title="Goat",caption="* Feature unavailable in goat RNA matrix")
le_mouse$pct_expressed <- le_mouse$pct_detected
le_mouse$scaled_average_expression <- le_mouse$expression_z
le_mouse$cell_type <- le_mouse$group
pm <- dot(le_mouse,le_de$gene,mouse_levels)+labs(title="Mouse")
save(patchwork::wrap_plots(pd,pm,nrow=1,guides="collect"),"FigS6","optional_leading_edge_DotPlot",176,103)
write(as.data.frame(sessionInfo()$R.version[c("version.string","platform")]),"R_version")
