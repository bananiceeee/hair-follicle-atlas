# Plot-only: run after 03_plot_goat_projection.R. Read existing summaries only.
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
library(ggplot2)
archive <- "D:/Desktop/water/AROH_thesis_archive"
# Supplemental Figure 2: matched members and top50/top100 score comparison.
# The comparison uses the current pooled cell-type means.
tmp <- file.path(archive,"figures/Fig2/supplement/03_mapping_stability")
dir.create(tmp,recursive=TRUE,showWarnings=FALSE)
selected <- read.csv(file.path(archive,"figures/Fig2/source_data/selected_14_programs_top50_top100.csv"))
prefixes <- c("HighCHD_DEGup","LowCHD_DEGdown","CHDpos_WGCNAdarkgreen","CHDneg_WGCNAmagenta",
              "ATP6V1B1_All","GJA1_All","GPRC5D_All")
display <- c("High-CHD-up\nDEG","Low-CHD-up\nDEG","CHD-positive\nWGCNA","CHD-negative\nWGCNA",
             "ATP6V1B1\nmetagene","GJA1\nmetagene","GPRC5D\nmetagene")
selected$gene_set <- factor(selected$prefix,levels=prefixes,labels=display)
selected$size <- factor(selected$top_n,levels=c(50,100),labels=c("top50","top100"))
selected$count_label <- paste0(selected$n_genes_matched,"/",selected$n_genes_requested)
p_match <- ggplot(selected,aes(gene_set,match_rate,fill=size)) +
  geom_col(position=position_dodge(width=.76),width=.68) +
  geom_text(aes(label=count_label),position=position_dodge(width=.76),vjust=-.4,size=6/2.845) +
  scale_fill_manual(values=c(top50="#426B8F",top100="#A4BED0")) +
  scale_y_continuous(limits=c(0,1.12),breaks=c(0,.25,.5,.75,1),labels=scales::percent_format(accuracy=1)) +
  labs(x=NULL,y="Matched gene fraction",fill=NULL) +theme_classic(base_size=7) +
  theme(axis.text=element_text(size=6),legend.position="top",legend.text=element_text(size=6))
paper_ggsave(file.path(tmp,"A_gene_matching.pdf"),p_match,width=175,height=75,units="mm",bg="white")
scores <- read.csv(file.path(archive,"figures/Fig2/source_data/goat_celltype_program_scores_current.csv"))
comparison_path <- file.path(archive,"figures/Fig2/source_data/top50_top100_comparison_summary.csv")
comparison <- read.csv(comparison_path)
means <- merge(scores[scores$top_n == 50L, c("prefix", "group", "mean_score")],
               scores[scores$top_n == 100L, c("prefix", "group", "mean_score")],
               by = c("prefix", "group"), suffixes = c("_top50", "_top100"))
stopifnot(nrow(means) == nrow(scores) / 2L, !anyDuplicated(means[c("prefix", "group")]))
for (i in seq_len(nrow(comparison))) {
  m <- means[means$prefix == comparison$prefix[i], ]
  stopifnot(nrow(m) > 1L)
  comparison$celltype_mean_spearman[i] <- cor(m$mean_score_top50, m$mean_score_top100, method = "spearman")
  comparison$peak_celltype_top50[i] <- m$group[which.max(m$mean_score_top50)]
  comparison$peak_celltype_top100[i] <- m$group[which.max(m$mean_score_top100)]
}
write.csv(means, file.path(archive,"figures/Fig2/source_data/top50_top100_celltype_means.csv"), row.names = FALSE)
write.csv(comparison, comparison_path, row.names = FALSE)
rho <- setNames(comparison$celltype_mean_spearman,comparison$prefix)
facet_labels <- paste0(gsub("\n"," ",display),"\nrho = ",sprintf("%.2f",rho[prefixes]))
means$gene_set <- factor(means$prefix,levels=prefixes,labels=facet_labels)
p_comparison <- ggplot(means,aes(mean_score_top50,mean_score_top100)) +
  geom_hline(yintercept=0,colour="grey85",linewidth=.2) +
  geom_vline(xintercept=0,colour="grey85",linewidth=.2) +
  geom_abline(slope=1,intercept=0,colour="grey60",linetype=2,linewidth=.3) +
  geom_point(size=1.35,colour="#426B8F") +
  facet_wrap(~gene_set,ncol=4,scales="fixed") +
  labs(x="Cell-type mean module score | top50",y="Cell-type mean module score | top100") +
  theme_bw(base_size=7) + theme(panel.grid=element_blank(),
    panel.border=element_rect(colour="black",linewidth=.35),strip.background=element_blank(),
    strip.text=element_text(size=7,face="bold"),axis.text=element_text(size=6),
    panel.spacing=grid::unit(2.5,"mm"))
paper_ggsave(file.path(tmp,"B_top50_top100_mean_scores.pdf"),p_comparison,width=175,height=105,units="mm",bg="white")
write.csv(selected,file.path(archive,"figures/Fig2/source_data/11_S2_gene_matching_data.csv"),row.names=FALSE)
write.csv(means,file.path(archive,"figures/Fig2/source_data/12_S2_top50_top100_mean_scores.csv"),row.names=FALSE)
message("ANNOTATION_REVIEW_AND_S2_PANELS_COMPLETE")
