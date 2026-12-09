args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
out <- args[1]
tables <- file.path(out,"tables")
figures <- file.path(out,"figures")
read <- function(n) read.csv(file.path(tables,paste0(n,".csv")),stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(ggplot2);library(fgsea);library(patchwork)})
score <- read("mouse_subtype_module_summary")
cells <- read("mouse_cell_module_scores")
gsea <- read("GSEA_fgseaMultilevel_all")
comp <- read("GSEA_top50_top100_stability")
maps <- read("gene_set_orthology_and_RNA_match_summary")
ranks <- read("goat_mouse_within_atlas_score_ranks")
curves <- readRDS(file.path(out,"inputs/GSEA_curve_inputs.rds"))
groups <- c("ORS B1","ORS B2","ORS SB/HFSC","uHF","uCP","mCP","S100a8+CP","IRS/CX","Unknown","SG")
eligible <- c("ORS B1","ORS B2","ORS SB/HFSC","uHF","uCP","S100a8+CP")
programs <- unique(score$gene_set)
theme_set(theme_minimal(base_size=9, base_family="sans")+
 theme(panel.grid=element_blank(),plot.title=element_text(face="bold"),
       axis.title=element_blank(),plot.title.position="plot"))
style_tiles <- function() theme(axis.text.x=element_text(angle=36,hjust=1,vjust=1,color="#26333F"),
 axis.text.y=element_text(color="#26333F"),plot.margin=margin(8,12,12,8))
save <- function(p,name,w,h) {
  path <- file.path(figures,paste0(name,".pdf"))
  ggsave(path,p,width=w,height=h,device=grDevices::cairo_pdf,bg="white")
  message("Saved ",name)
}
continuous <- function(name,limit) scale_fill_gradient2(low="#38649B",mid="#F8F7F5",high="#AB3748",
  midpoint=0,limits=c(-limit,limit),na.value="#E0E0E0",name=name)
score_max <- max(abs(score$mean),na.rm=TRUE)
z_max <- max(abs(score$within_gene_set_z),na.rm=TRUE)
for (n in c(50L,100L)) {
  s <- subset(score,top_n==n)
  s$cell_type <- factor(s$cell_type,groups)
  s$gene_set <- factor(s$gene_set,rev(programs))
  for (j in c("mean","within_gene_set_z")) {
    is_z <- j=="within_gene_set_z"
    lim <- if(is_z) z_max else score_max
    name <- if(is_z) "Within-set z score" else "Mean module score"
    p <- ggplot(s,aes(cell_type,gene_set,fill=.data[[j]]))+
      geom_tile(color="white",linewidth=.6)+
      geom_text(aes(label=ifelse(is.na(.data[[j]]),"NA",if(is_z) sprintf("%.2f",.data[[j]]) else sprintf("%.3f",.data[[j]])),
                    color=abs(.data[[j]])>.68*lim),size=2.8)+
      scale_color_manual(values=c("FALSE"="#17232D","TRUE"="white"),guide="none")+
      continuous(name,lim)+style_tiles()+
      labs(title=paste("Goat gene sets in the mouse follicle atlas | top",n,sep=""),
           subtitle=if(is_z) "Standardized within each gene set across ten mouse subtypes" else "Unscaled within-atlas means of per-cell RNA module scores")
    save(p,paste0("mouse_top",n,if(is_z) "_within_set_z_heatmap" else "_mean_score_heatmap"),9.2,4.55)
  }
  a <- subset(cells,top_n==n)
  a$cell_type <- factor(a$cell_type,rev(groups))
  a$gene_set <- factor(a$gene_set,programs)
  a$panel <- factor(paste0(a$gene_set," (",a$RNA_members," genes)"),
    levels=paste0(programs," (",maps$RNA_members[match(paste(programs,n),paste(maps$gene_set,maps$top_n))]," genes)"))
  p <- ggplot(a,aes(cell_type,score))+
    geom_hline(yintercept=0,color="#AAAAAA",linewidth=.3)+
    geom_boxplot(width=.62,fill="#94B0C6",color="#23455F",outlier.shape=NA,linewidth=.28)+
    coord_flip()+facet_wrap(~panel,ncol=3,scales="free_x")+
    theme(axis.text=element_text(size=7),strip.text=element_text(size=8,face="bold"),
      panel.grid.major.x=element_line(linewidth=.2,color="#E6E6E6"),panel.spacing=grid::unit(8,"pt"))+
    labs(title=paste0("Per-cell module score distributions | top",n),
       subtitle="Boxes show median and IQR; whiskers extend up to 1.5 times the IQR. Pooled cells are descriptive.")
  save(p,paste0("mouse_top",n,"_module_score_distributions"),11,8.5)
}
both_nes <- max(abs(gsea$NES),na.rm=TRUE)
for (n in c(50L,100L)) {
  d <- subset(gsea,top_n==n)
  d$cell_type <- factor(d$cell_type,eligible)
  d$gene_set <- factor(d$gene_set,rev(programs))
  d$label <- ifelse(d$status=="tested",
    sprintf("%+.2f%s",d$NES,ifelse(d$FDR_global<.05," *","")),
    ifelse(d$status=="below_minSize_15",paste0("NT (",d$effective_members,")"),"NA"))
  bright <- d$status=="tested" & abs(d$NES)>.68*both_nes
  d$ink <- ifelse(bright,"white","#17232D")
  p <- ggplot(d,aes(cell_type,gene_set,fill=NES))+
    geom_tile(color="white",linewidth=.7)+geom_text(aes(label=label,color=ink),size=3.15)+
    scale_color_identity()+continuous("NES",both_nes)+style_tiles()+
    labs(title=paste0("Cross-species preranked GSEA | top",n),
      subtitle=paste0("H vs L mouse DESeq2 Wald statistic. Positive NES = H-up end; negative NES = L-up end.\n",
        "* global BH FDR < 0.05; NT = fewer than 15 effective members (count in brackets)."))
  save(p,paste0("GSEA_top",n,"_NES_heatmap"),8.65,4.8)
}
s <- subset(comp,status_top50=="tested"&status_top100=="tested")
s$significant <- ifelse(s$both_FDR_lt_0_05,"FDR < 0.05 at both sizes","Other tested pairs")
s$annotation <- ifelse(s$both_FDR_lt_0_05,paste(s$gene_set,s$cell_type,sep=" | "),NA_character_)
p <- ggplot(s,aes(NES_top50,NES_top100,color=significant))+
  geom_vline(xintercept=0,color="#CCC",linewidth=.25)+geom_hline(yintercept=0,color="#CCC",linewidth=.25)+
  geom_abline(slope=1,intercept=0,lty=2,color="#97A0A6")+
  geom_point(size=2.2)+
  ggrepel::geom_text_repel(aes(label=annotation),size=2.9,na.rm=TRUE,seed=37,
     min.segment.length=0,max.overlaps=Inf,show.legend=FALSE)+
  scale_color_manual(values=c("FDR < 0.05 at both sizes"="#A9284C","Other tested pairs"="#47749B"),name=NULL)+
  coord_equal()+theme(axis.title=element_text(),legend.position="bottom")+
  labs(x="NES | top50",y="NES | top100",title="GSEA sensitivity to gene-set size",
       subtitle="Only combinations with a valid test at both sizes")
save(p,"GSEA_top50_top100_NES_stability",7.4,5.4)
d <- subset(gsea,top_n==50 & status=="tested")
best <- function(q) q[order(q$FDR_global,q$p_value,q$cell_type,q$prefix)[1],,drop=FALSE]
null <- subset(d,FDR_global>=.05)
show <- rbind(best(subset(d,NES>0)),best(subset(d,NES<0)),
  best(subset(null,cell_type=="ORS B1" & prefix=="ATP6V1B1_All")))
show$selection <- c("lowest_FDR_positive_top50","lowest_FDR_negative_top50","matched_ORS_B1_ATP6V1B1_context")
write.csv(show,file.path(tables,"GSEA_curve_selection.csv"),row.names=FALSE)
fig <- lapply(seq_len(nrow(show)),function(i) {
  z <- show[i,]
  r <- curves$ranks[[z$cell_type]]
  m <- curves$map
  pathway <- unique(m$mouse_symbol[m$prefix==z$prefix & m$top_n==z$top_n & m$status=="one_to_one"])
  pathway <- intersect(pathway,names(r))
  stopifnot(length(pathway)==z$effective_members)
  fgsea::plotEnrichment(pathway,r)+
   theme_minimal(base_size=8)+theme(panel.grid.minor=element_blank(),plot.title=element_text(face="bold",size=9))+
   labs(title=paste(z$gene_set,z$cell_type,sep=" | "),y="Running enrichment score",
    subtitle=sprintf("NES %+.2f   P %.3g   global FDR %.3g   n = %d",
                      z$NES,z$p_value,z$FDR_global,z$effective_members),
    x="Ranked genes (H-up end to L-up end)")
})
save(wrap_plots(fig,nrow=1)+plot_annotation(title="Selected top50 enrichment curves"),"GSEA_top50_selected_enrichment_curves",13.5,3.95)
