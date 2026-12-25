# --- Figure S1 Supplementary: Setup & packages ---
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(scales)
library(ggpubr)
library(cowplot)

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
tissue_levels <- c("Embryo", "Yolksac", "Head", "Parenchyma", "ChP", "Pia", "Skull", "Dura")
pairwise_comps <- list(c("16W+", "CS"), c("9-13W", "CS"), c("16W+", "9-13W"))

brain$group_big <- factor(brain$group_big, levels = alllevels)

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

# --- Figure S1A: Marker DotPlot ---
big_marker <- c(
  "SPINK2", "CD34",
  "CD79A", "MS4A1",
  "IL7R", "IL1R1", "RORC", "IL23R",
  "GNLY", "KLRD1",
  "CCR7", "CD3E", "CD3G",
  "GP9", "PF4",
  "CPA3", "TPSAB1", "HDC",
  "FCGR3B", "CSF3R",
  "MMP9", "ACP5",
  "CLEC10A", "CD1C",
  "S100A8", "S100A9", "FCN1", "LYZ",
  "C3", "P2RY12", "TMEM119", "SALL1",
  "MRC1", "LYVE1", "DAB2"
)
marker_order <- rev(unique(big_marker))

dot_data <- DotPlot(brain, features = marker_order, cluster.idents = FALSE, group.by = "group_big")$data
dot_data$id <- factor(dot_data$id, levels = rev(alllevels))
dot_data$features.plot <- factor(dot_data$features.plot, levels = marker_order, ordered = TRUE)
dot_data$avg.exp.scaled <- pmin(pmax(dot_data$avg.exp.scaled, -1.5), 1.5)

p_dot <- ggplot(dot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(fill = avg.exp.scaled, size = pct.exp), shape = 21, color = "grey40", stroke = 0.3) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
    midpoint = 0, limits = c(-1.5, 1.5), name = "Mean exp\n(scaled)"
  ) +
  scale_size_continuous(range = c(0.5, 6), breaks = c(0, 25, 50, 75, 100), name = "% Expressed") +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_text(color = "black"),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.box.spacing = unit(0.2, "cm")
  )

ggsave("Figure_S1A_dotplot.pdf", plot = p_dot, width = 11, height = 5.5)

# --- Figure S1B: Per-tissue UMAP highlight panels ---
cns_levels <- c("Others", alllevels)
p_s1b <- lapply(tissue_levels, function(tis) {
  tmp_obj <- brain
  tmp_obj$cns <- factor(
    ifelse(tmp_obj$Tissue == tis, as.character(tmp_obj$group_big), "Others"),
    levels = cns_levels
  )

  DimPlot(
    tmp_obj,
    reduction = "mcumap",
    label = FALSE,
    repel = TRUE,
    pt.size = 0.3,
    ncol = 1,
    order = TRUE,
    group.by = "cns",
    cols = mycol_all,
    raster = FALSE
  ) +
    theme_bw() +
    labs(x = "", y = "", title = tis, color = "") +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank(),
      panel.grid = element_blank(),
      text = element_text(size = 12, face = "bold"),
      plot.title = element_text(hjust = 0.5)
    )
})

p_s1b_grid <- cowplot::plot_grid(plotlist = p_s1b, ncol = 4)
ggsave("Figure_S1b.pdf", plot = p_s1b_grid, width = 22, height = 12)

# --- Figure S1C: Per-sample cell-type jitter comparisons ---
brain_noadult <- subset(brain, Time != "Adult")
brain_noadult$t_group <- ifelse(
  brain_noadult$Time %in% cs_stages, "CS",
  ifelse(brain_noadult$Time %in% mid_stages, "9-13W", "16W+")
)

resp_s1c <- calc_sample_freq(brain_noadult, "t_group")

p_s1c <- lapply(levels(resp_s1c$celltype), function(ct) {
  ggplot(resp_s1c[resp_s1c$celltype == ct, ], aes(x = t_group, y = freq, fill = celltype, color = celltype)) +
    geom_jitter(width = 0.2, height = 0, alpha = 1, shape = 21, size = 2.5, color = "black", stroke = 0.5) +
    scale_fill_manual(values = mycol_all) +
    ggpubr::stat_compare_means(comparisons = pairwise_comps, label = "p.signif") +
    gg.theme +
    theme(strip.text = element_text(face = "bold"), legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    labs(title = ct, x = "", y = "% cell", color = "")
})

p_s1c_grid <- cowplot::plot_grid(plotlist = p_s1c[seq_len(min(12L, length(p_s1c)))], ncol = 6)
ggsave("Figure_S1c_grid.pdf", plot = p_s1c_grid, width = 18, height = 6)