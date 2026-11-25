# Plot-only: read audit summaries and existing projection tables.
Sys.setlocale("LC_CTYPE", "English_United States.utf8")
options(device = function(...) grDevices::pdf(file = NULL, ...))
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/publication_plot_style.R")
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr)})
archive <- "D:/Desktop/water/AROH_thesis_archive"
audit <- file.path(archive, "results/annotation_review_2026-11-08")
out <- file.path(audit, "figures") # overridden per dataset below
dir.create(out, recursive=TRUE, showWarnings=FALSE)
panels <- read.csv(file.path(audit, "01_all_panel_definitions.csv"))
availability <- read.csv(file.path(audit, "05_marker_availability_all_datasets.csv"))
source("D:/Desktop/water/AROH_thesis_archive/code/00_shared/annotation_plot_contract.R")
datasets <- c("goat", "mouse_primary", "mouse_secondary")
colours <- c("#5E4FA2", "#3288BD", "#66C2A5", "#ABDDA4", "#E6F598",
             "#FFFFBF", "#FEE08B", "#FDAE61", "#F46D43", "#D53E4F", "#9E0142")
panel_headers <- c(Pan_epithelial="Pan-epi", Basal_keratinocytes="Basal IFE",
  Suprabasal_keratinocytes="Supra IFE", Terminal_differentiated_keratinocytes="Terminal IFE",
  ORS_HFSC_like_keratinocytes="ORS/HFSC", KRT79_epithelial_cells="KRT79+",
  Glandular_ductal_epithelial_cells="Ductal", Sebaceous_lipid_program="SG",
  TAC_Matrix_like_keratinocytes="Cycling", IRS_cells="IRS", CX_cells="CX", ME_cells="ME",
  Companion_layer_like="CP-like", Keratinocyte_activation_stress="Activation",
  Dermal_fibroblasts="FIB", DP_like_cells="DP-like", DS_like_cells="DS-like",
  Pericytes_smooth_muscle_cells="Peri/SMC", Endothelial_cells="Endo", Immune_cells="Immune",
  Melanocytes="Mel", Schwann_neural_cells="Neural", Adipocytes_preadipocytes="Adipo",
  Muscle_cells="Muscle", Inner_layer_cluster="IL", Suprabasal_outer_layer="sbOL",
  Basal_outer_layer="bOL", ORS_1ST="ORS1", ORS_B1="B1", ORS_B2="B2", LPC="LPC",
  ORS_SB="ORS SB", mCP="mCP", uCP="uCP", GL_Matrix_TAC="GL/TAC", IRS="IRS", CX="CX", ME="ME")
write.csv(data.frame(original_marker_group=names(panel_headers),plot_header=unname(panel_headers)),
  file.path(audit,"13_plot_marker_group_header_key.csv"),row.names=FALSE)
make_dotplot <- function(panel, expression, labels, title=NULL) {
  panel$marker_group_original <- panel$marker_group
  use_short <- panel$marker_group %in% names(panel_headers)
  panel$marker_group[use_short] <- panel_headers[panel$marker_group[use_short]]
  panel$marker_query <- toupper(panel$marker_query)
  panel <- panel[!duplicated(paste(panel$marker_group, panel$marker_query)), ]
  group_order <- unique(panel$marker_group)
  expression <- expression %>% group_by(gene) %>% mutate(
    scaled_expression = if (sd(mean_log_of_mean) > 0) as.numeric(scale(mean_log_of_mean)) else 0) %>% ungroup()
  df <- inner_join(panel, expression, by="marker_query", relationship="many-to-many")
  df$marker_group <- factor(df$marker_group, levels=group_order)
  df$key <- paste(df$marker_group, df$gene, sep="___")
  key_order <- unique(df$key[order(df$group_order, df$marker_order)])
  df$key <- factor(df$key, levels=key_order)
  df$row_label <- paste0("c", df$group, " | ", labels[as.character(df$group)])
  row_order <- paste0("c", names(labels), " | ", labels)
  df$row_label <- factor(df$row_label, levels=rev(row_order))
  p <- ggplot(df, aes(key,row_label)) +
    geom_point(aes(size=pct_expressing, colour=scaled_expression)) +
    scale_size_area(max_size=2.1, limits=c(0,100), breaks=c(0,25,50,75,100), name="Percent expressed") +
    scale_colour_gradientn(colours=colours, limits=c(-2,2),oob=scales::squish,name="Average expression\nscaled by gene") +
    scale_x_discrete(labels=function(x) sub("^.*___","",x)) +
    facet_grid(cols=vars(marker_group),scales="free_x",space="free_x",switch="x") +
    labs(x=NULL,y=NULL,title=title) + theme_classic(base_size=7) +
    theme(panel.spacing.x=grid::unit(0,"pt"),legend.title=element_text(size=6),
      legend.text=element_text(size=6),axis.text.x=element_text(angle=90,size=6,hjust=1,vjust=.5),
      axis.text.y=element_text(size=6),plot.title=element_text(size=7,face="bold"),
      plot.margin=margin(3,3,3,3))
  list(plot=p,data=df)
}
for (ds in datasets) {
  cluster <- if(ds=="mouse_secondary") "hf_subcluster" else "seurat_clusters"
  label <- switch(ds,goat="cell_type",mouse_primary="hf_reference_like_final",mouse_secondary="hf_subtype_label")
  expr <- read.csv(file.path(audit,paste0("03_",ds,"_expression_by_",cluster,".csv")))
  meta <- read.csv(file.path(audit,paste0("02_",ds,"_metadata_snapshot.csv")))
  label_table <- unique(meta[,c(cluster,label)])
  label_table <- label_table[order(as.integer(label_table[[cluster]])),]
  labels <- setNames(as.character(label_table[[label]]),as.character(label_table[[cluster]]))
  fig <- switch(ds, goat="Fig1", mouse_primary="Fig4", mouse_secondary="Fig5")
  folder <- switch(ds, goat="10_full_marker_panels", mouse_primary="05_full_marker_panels", mouse_secondary="05_full_marker_panels")
  out <- file.path(archive,"figures",fig,"supplement",folder)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  if (ds == "goat") labels <- setNames(paper_goat_labels(labels), names(labels))
  if (ds == "mouse_primary") {
    current <- read.csv(file.path(archive,"inputs/manual_annotations/T2_whole_skin_paper_final.csv"))
    labels <- setNames(current$hf_reference_like_final[match(names(labels),as.character(current$cluster))], names(labels))
  }
  height <- if (ds=="mouse_primary") 115 else 95
  full <- panels[panels$dataset==ds & panels$role=="annotation_full",]
  groups <- unique(full$marker_group)
  pages <- split(groups,ceiling(seq_along(groups)/6))
  book <- file.path(out,paste0(ds,"_complete_marker_panel.pdf"))
  # Build gtables before opening the book device: font/layout measurement can
  # initialize a PDF page, which otherwise leaves a blank first page.
  prepared_pages <- lapply(seq_along(pages), function(i) {
    page <- full[full$marker_group %in% pages[[i]],]
    result <- make_dotplot(page,expr,labels,paste0(ds," | complete panel ",i,"/",length(pages)))
    paper_prepare(result$plot,"complete_DotPlot")
  })
  grDevices::cairo_pdf(book,width=175/25.4,height=height/25.4,onefile=TRUE)
  for(i in seq_along(pages)) {
    prepared <- prepared_pages[[i]]
    grid::grid.newpage(); grid::grid.draw(prepared)
    ggplot2::ggsave(file.path(out,paste0(ds,"_complete_marker_panel_page",sprintf("%02d",i),".png")),
      prepared,width=175,height=height,units="mm",dpi=600,bg="white")
  }
  dev.off()
}

