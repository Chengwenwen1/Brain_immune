# --- Figure 1 Main: Setup & packages ---
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(ggalluvial)
library(scales)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(ggpubr)
library(cowplot)
library(patchwork)

brain <- readRDS("~/Project/Brain/data/brain_immune.Rds")

mycol_all <- c(
  "B"            = "#5FA0CA",
  "DC"           = "#A6CEE3",
  "LMPP"         = "#A99099",
  "MK"           = "#B09C85",
  "Mast cell"    = "#8491B4",
  "Mac"          = "#87BBA5",
  "Microglia"    = "#B64846",
  "Ery"          = "#E47B7F",
  "Mono"         = "#D1AAB7",
  "NK"           = "#FDD9CD",
  "Osteoclast"   = "#FBF0C4",
  "HSPC"         = "#D3BF61",
  "Stromal cell" = "#CB997E",
  "T"            = "#E47B7F",
  "ILC3"         = "#FFA21E",
  "MEP"          = "#F4A261",
  "GMP"          = "#2A9D8F",
  "Neutrophil"   = "#577590",
  "Others"       = "lightgray"
)

alllevels <- c(
  "Mac", "Microglia", "Mono", "DC", "Osteoclast",
  "Neutrophil", "Mast cell", "MK",
  "T", "NK", "ILC3", "B", "HSPC"
)

cs_stages <- c(
  "CS10", "CS11", "CS12", "CS13", "CS14", "CS15",
  "CS16", "CS17", "CS18", "CS19", "CS21", "CS22", "CS23"
)
mid_stages <- c("9W", "10W", "12W", "13W")
group_levels <- c("CS", "9-13W", "16W+")
time_levels <- c(cs_stages, mid_stages, "16W", "17W", "18W", "23W")
tissue_levels <- c("Embryo", "Yolksac", "Head", "Parenchyma", "ChP", "Pia", "Skull", "Dura")
pairwise_comps <- list(c("16W+", "CS"), c("9-13W", "CS"), c("16W+", "9-13W"))

brain$group_big <- factor(brain$group_big, levels = alllevels)

# Compute per-sample cell-type proportions joined with sample metadata
calc_sample_freq <- function(obj, group_col) {
  count_mat <- table(obj$sampleID, obj$group_big)
  prop_mat <- prop.table(count_mat, margin = 1)

  df <- as.data.frame(t(prop_mat)) %>%
    rownames_to_column(var = "celltype") %>%
    pivot_longer(cols = -celltype, names_to = "sampleID", values_to = "freq")

  meta_sub <- obj@meta.data %>%
    dplyr::select(sampleID, all_of(group_col), Tissue) %>%
    distinct()

  df %>%
    left_join(meta_sub, by = "sampleID") %>%
    mutate(
      celltype = factor(celltype, levels = alllevels),
      !!group_col := factor(.data[[group_col]], levels = group_levels)
    )
}

# Shared alluvial plot builder for proportions across x_col
plot_alluvial <- function(df, x_col, x_levels, stratum_width = 0.5, y_lab = "% Cell", title_txt = NULL) {
  prop_mat <- prop.table(table(df$group_big, df[[x_col]]), margin = 2)
  plot_df <- as.data.frame.table(prop_mat, responseName = "Freq", stringsAsFactors = FALSE)
  colnames(plot_df) <- c("group_big", "x_val", "Freq")
  plot_df$x_val <- factor(plot_df$x_val, levels = x_levels)
  plot_df$group_big <- factor(plot_df$group_big, levels = alllevels)

  ggplot(
    plot_df,
    aes(
      x = x_val, y = Freq,
      fill = group_big, stratum = group_big, alluvium = group_big, label = group_big
    )
  ) +
    ggalluvial::geom_stratum(width = stratum_width, colour = NA) +
    ggalluvial::geom_flow(width = 0.5, alpha = 0.4, knot.pos = 0) +
    scale_fill_manual(values = mycol_all) +
    scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
    labs(x = if (is.null(title_txt)) "" else "Time", y = y_lab, title = title_txt) +
    theme(
      axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 0.5),
      legend.title = element_blank(),
      panel.background = element_blank(),
      axis.line = element_line(),
      axis.ticks = element_line(),
      text = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 10)
    )
}

# --- Figure 1B: UMAP of immune cell groups ---
p_umap <- DimPlot(
  brain,
  reduction = "mcumap",
  label = TRUE,
  repel = TRUE,
  group.by = "group_big",
  cols = mycol_all
) +
  theme_bw() +
  labs(x = NULL, y = NULL, color = NULL)

ggsave("Figure_1B_mcumap.pdf", plot = p_umap, width = 7, height = 6)

# --- Shared non-Adult subset & stage grouping ---
brain_noadult <- subset(brain, Time != "Adult")
brain_noadult$t_group <- ifelse(
  brain_noadult$Time %in% cs_stages, "CS",
  ifelse(brain_noadult$Time %in% mid_stages, "9-13W", "16W+")
)

# --- Figure 1C: Alluvial proportions by developmental stage ---
p_1c <- plot_alluvial(brain_noadult@meta.data, "t_group", group_levels)
ggsave("Figure_1c_dotplot.pdf", plot = p_1c, width = 11, height = 5.5)

# --- Figure 1D: Ro/e enrichment heatmap ---
roe_mat <- table(brain_noadult$Tissue, brain_noadult$group_big)
roe_mat <- t(t(roe_mat / rowSums(roe_mat)) / colSums(roe_mat) * sum(roe_mat))
roe_mat <- roe_mat[tissue_levels, alllevels, drop = FALSE]

col_fun <- colorRamp2(c(0, 1, 2, 3), c("#FFFFFF", "#FEE0D2", "#FC9272", "#A50F15"))
column_ha <- HeatmapAnnotation(
  Group = factor(colnames(roe_mat), levels = alllevels),
  col = list(Group = mycol_all[alllevels]),
  show_annotation_name = FALSE,
  simple_anno_size = unit(0.4, "cm")
)

ht_1d <- Heatmap(
  roe_mat,
  name = "Ro/e",
  col = col_fun,
  top_annotation = column_ha,
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 1),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 9, fontface = "bold"),
  column_names_gp = gpar(fontsize = 9, fontface = "bold"),
  column_names_rot = 90,
  cell_fun = function(j, i, x, y, width, height, fill) {
    val <- roe_mat[i, j]
    marker <- if (is.na(val)) "" else if (val > 3) "+++" else if (val > 2) "++" else if (val > 1) "+" else ""
    if (nzchar(marker)) grid.text(marker, x, y, gp = gpar(fontsize = 7, fontface = "bold", col = "black"))
  },
  heatmap_legend_param = list(
    at = c(0, 0.5, 1, 1.5, 2, 2.5, 3),
    labels = c("0", "0.5", "1 (Base)", "1.5", "2 (+)", "2.5 (++)", ">3 (+++)"),
    title = "Ro/e",
    labels_gp = gpar(fontsize = 7),
    title_gp = gpar(fontsize = 8, fontface = "bold"),
    grid_height = unit(4, "mm"),
    grid_width = unit(4, "mm")
  )
)

draw(ht_1d, merge_legend = TRUE)

# --- Figure 1E: Per-tissue alluvial plots across timepoints ---
meta_noadult <- brain_noadult@meta.data
meta_noadult$group_big <- as.character(meta_noadult$group_big)

tissue_plots <- lapply(tissue_levels, function(tis) {
  sub_df <- meta_noadult[meta_noadult$Tissue == tis, , drop = FALSE]
  cnt <- table(sub_df$group_big, sub_df$Time)
  sub_df <- sub_df[sub_df$group_big %in% rownames(cnt)[rowSums(cnt) > 20], , drop = FALSE]
  plot_alluvial(sub_df, "Time", time_levels, stratum_width = 0.6, y_lab = "Cell proportion", title_txt = tis) +
    theme(legend.position = "none")
})
names(tissue_plots) <- tissue_levels
wrap_plots(tissue_plots, nrow = 1)

# --- Figure 1F: Tissue-specific comparisons for ILC3 and Microglia ---
sub_1f <- subset(brain_noadult, Tissue != "Thighbone" & Tissue != "Spleen")
resp_1f <- calc_sample_freq(sub_1f, "t_group")

tissue_targets <- list(ILC3 = c("Dura", "Pia", "ChP"), Microglia = "ChP")
p_1f <- lapply(names(tissue_targets), function(ct) {
  tdata <- subset(resp_1f, celltype == ct & Tissue %in% tissue_targets[[ct]])
  ggpubr::ggboxplot(
    tdata, x = "t_group", y = "freq", color = "celltype",
    facet.by = "Tissue", ncol = 6, palette = mycol_all, width = 0.6
  ) +
    geom_jitter(aes(color = celltype), width = 0.12, size = 1, alpha = 0.8) +
    ggpubr::stat_compare_means(comparisons = pairwise_comps, label = "p.signif") +
    gg.theme +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      text = element_text(size = 12, face = "bold")
    ) +
    labs(title = ct, x = "", y = "Fraction of cells", color = "")
})

p_1f_grid <- cowplot::plot_grid(plotlist = p_1f, ncol = 2, rel_widths = c(2.3, 1))
ggsave("Figure_1F_grid.pdf", plot = p_1f_grid, width = 12, height = 6)