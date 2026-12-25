library(Seurat)
library(ggplot2)
library(dplyr)
library(SingleCellExperiment)
library(slingshot)
library(RColorBrewer)
library(viridis)
library(monocle3)
library(SeuratWrappers)
library(corrplot)
library(ggrepel)
library(ggpubr)
library(patchwork)

dir.create("results", showWarnings = FALSE, recursive = TRUE)

sub6_mm_colors <- c(
  "Mac"                 = "#4995A7",
  "Mac progenitor"      = "#6D597A",
  "Microglia precursor" = "#D7A49E",
  "Microglia_neg"       = "#F7C9A3",
  "Microglia_HLAlow"    = "#E76F51",
  "Microglia_HLAhigh"   = "#9E2A1E"
)
sub6_mm_order <- names(sub6_mm_colors)

# --- Figure 2A: UMAP of myeloid subpopulations ---
sub6_mm <- readRDS("~/Project/Brain/data/mm/mmobj_anno.RDS")
sub6_mm$group <- factor(sub6_mm$group, levels = sub6_mm_order)

p_2a <- DimPlot(
  object = sub6_mm,
  reduction = "mcumap",
  group.by = "group",
  cols = sub6_mm_colors,
  repel = TRUE,
  order = FALSE,
  pt.size = 0.4,
  label = TRUE
) + theme_classic()
ggsave("results/Figure_2A.pdf", plot = p_2a, width = 7, height = 6)

# --- Figure 2B: Marker gene stacked violin plot ---
marker_genes <- c(
  "MRC1", "LYVE1", "HMGA2", "MKI67", "TOP2A",
  "C3", "P2RY12", "TMEM119", "HLA-DRA", "HLA-DRB1"
)
Idents(sub6_mm) <- factor(sub6_mm$group, levels = rev(sub6_mm_order))

sub6_mm <- sub6_mm %>%
  NormalizeData(normalization.method = "LogNormalize", verbose = FALSE) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000, verbose = FALSE) %>%
  ScaleData(features = VariableFeatures(.), verbose = FALSE)

p_2b <- VlnPlot(
  object = sub6_mm,
  features = marker_genes,
  fill.by = "ident",
  stack = TRUE,
  cols = sub6_mm_colors
) + NoLegend()
ggsave("results/Figure_2B.pdf", plot = p_2b, width = 10, height = 6)

# --- Figure 2F: Slingshot & Monocle3 trajectory ---
run_trajectory_pipeline <- function(obj,
                                    reduction_name = "mcumap",
                                    cluster_col = "group",
                                    start_clus = "Mac progenitor",
                                    cols_map = sub6_mm_colors,
                                    resolution = 1e-3,
                                    interactive_order = TRUE,
                                    out_prefix = "results/Figure_2F") {
  sce <- as.SingleCellExperiment(obj)
  reducedDims(sce) <- SimpleList(UMAP = Embeddings(obj, reduction = reduction_name))

  sim <- slingshot(
    sce,
    clusterLabels = cluster_col,
    reducedDim = "UMAP",
    start.clus = start_clus,
    stretch = 0,
    omega = TRUE,
    omega_scale = 1
  )

  grp_vec <- as.character(colData(sim)[[cluster_col]])
  umap_emb <- reducedDims(sim)$UMAP
  n_lineages <- length(slingLineages(sim))
  curve_cols <- brewer.pal(max(3L, min(8L, n_lineages)), "Set1")[seq_len(max(1L, n_lineages))]

  pt <- slingPseudotime(sim)
  pseudotime <- if (is.matrix(pt)) rowMeans(pt, na.rm = TRUE) else as.numeric(pt)
  pal <- viridis(100, option = "C")
  pt_range <- range(pseudotime, na.rm = TRUE)
  col_idx <- findInterval(pseudotime, seq(pt_range[1], pt_range[2], length.out = 100), all.inside = TRUE)
  cell_cols <- ifelse(is.na(col_idx), "grey85", pal[col_idx])

  pdf(paste0(out_prefix, "_slingshot.pdf"), width = 15, height = 5)
  par(mfrow = c(1, 3))
  plot(umap_emb, pch = 16, asp = 1, col = cols_map[grp_vec], cex = 0.2, axes = FALSE, ann = FALSE)
  lines(SlingshotDataSet(sim), lwd = 2, type = "lineages", col = "black", show.constraints = TRUE)

  plot(umap_emb, pch = 16, asp = 1, col = cols_map[grp_vec], cex = 0.3, axes = FALSE, ann = FALSE)
  lines(SlingshotDataSet(sim), lwd = 2, type = "c", col = curve_cols)
  legend("right", legend = paste0("lineage", seq_len(n_lineages)), col = unique(curve_cols), inset = 0.7, pch = 16)

  plot(umap_emb, pch = 16, asp = 1, col = cell_cols, cex = 0.2, axes = FALSE, ann = FALSE)
  lines(SlingshotDataSet(sim), lwd = 2, type = "lineages", col = "black", show.constraints = TRUE)
  dev.off()

  obj@reductions[["umap"]] <- obj@reductions[[reduction_name]]
  cds_obj <- as.cell_data_set(obj)
  cds_obj <- cluster_cells(cds_obj, resolution = resolution)
  cds_obj <- learn_graph(cds_obj, use_partition = TRUE, close_loop = FALSE)

  p_grp <- plot_cells(
    cds_obj,
    label_groups_by_cluster = FALSE,
    color_cells_by = cluster_col,
    label_branch_points = FALSE,
    label_leaves = TRUE
  )
  ggsave(paste0(out_prefix, "_monocle3_group.pdf"), plot = p_grp, width = 7, height = 6)

  if (interactive_order) {
    cds_obj <- order_cells(cds_obj)
  }

  p_pt <- plot_cells(
    cds_obj,
    color_cells_by = "pseudotime",
    label_groups_by_cluster = FALSE,
    label_branch_points = FALSE,
    label_leaves = FALSE
  ) +
    theme_bw() +
    theme(
      axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
      panel.border = element_blank(), panel.grid = element_blank(),
      text = element_text(size = 12, face = "bold"), plot.title = element_text(hjust = 0.5)
    )
  ggsave(paste0(out_prefix, "_monocle3_pseudotime.pdf"), plot = p_pt, width = 7, height = 6)

  invisible(list(slingshot = sim, cds = cds_obj))
}

mono_mac <- readRDS("~/Project/Brain/data/mm/Mono_Mac.RDS")
res_mono_mac <- run_trajectory_pipeline(mono_mac, start_clus = "Mac progenitor")

# --- Shared result_list & signature scoring ---
result_list <- readRDS("~/Project/Brain/data/mm/obj_list.RDS")
score_signatures <- function(obj) {
  obj <- AddModuleScore(
    obj,
    features = list(Microglia_signature = Microglia_signature_genes, HLA_signature = HLA_signature_genes),
    name = "ModuleScore"
  )
  obj$Microglia_signature <- obj$ModuleScore1
  obj$HLA_signature <- obj$ModuleScore2
  obj
}
result_list <- lapply(result_list, score_signatures)

# --- Figure 2J: Spearman correlation matrix (uses result_list[["All"]]) ---
cor_df <- result_list[["All"]]@meta.data %>%
  dplyr::select(Slingshot = slingshot_pseudotime, Monocle3 = monocle3_pseudotime, RealTime = day) %>%
  na.omit()
cor_mat <- cor(cor_df, method = "spearman")
col_pal <- colorRampPalette(c("#fcfafc", "#F3EDF6", "#E2D2E9", "#C7A8D2", "#8E44AD"))(50)

pdf("results/Figure_2J.pdf", width = 6, height = 6)
corrplot(
  cor_mat,
  method = "circle", type = "lower", col = col_pal, col.lim = c(0, 1),
  diag = TRUE, order = "original", addCoef.col = "black", number.cex = 0.9, number.font = 2,
  tl.col = "black", tl.srt = 45, tl.cex = 1.0, pch.col = "white", pch.cex = 1.2,
  addgrid.col = "grey80", mar = c(0, 0, 2, 0), title = "All"
)
dev.off()

# --- Figure 2K: Pseudo-bulk PCA across Tissue-Time ---
Micro_4clusters <- readRDS("~/Project/Brain/data/mm/Micro_4clusters_scR.RDS")
tmp_pca <- subset(Micro_4clusters, Tissue != "Head" & Time != "Adult")
tmp_pca$tissue_time <- case_when(
  tmp_pca$Tissue == "ChP" & tmp_pca$Time %in% c("CS21", "CS22", "CS23") ~ "ChP_CS21-CS23",
  tmp_pca$Tissue == "ChP" & tmp_pca$Time %in% c("9W", "12W", "17W", "18W", "23W") ~ "ChP_9W-23W",
  tmp_pca$Tissue != "ChP" & tmp_pca$Time %in% c("12W", "16W", "23W") ~ "Pare_12W-23W",
  tmp_pca$Tissue != "ChP" & tmp_pca$Time == "CS19" ~ "Pare_CS19"
)

tmp_pca <- tmp_pca %>%
  NormalizeData(normalization.method = "LogNormalize", verbose = FALSE) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 1200, verbose = FALSE)

mat_hvg <- t(AverageExpression(tmp_pca, group.by = "tissue_time", assays = "RNA")$RNA)[, VariableFeatures(tmp_pca)]
pca_res <- prcomp(mat_hvg)
pc_var <- round(summary(pca_res)$importance[2, 1:2] * 100, 2)

pca_df <- data.frame(group = rownames(mat_hvg), PC1 = -pca_res$x[, 1], PC2 = pca_res$x[, 2]) %>%
  mutate(
    Tissue = ifelse(grepl("ChP", group), "ChP", "Parenchyma"),
    Stage = ifelse(grepl("CS", group), "Early (CS)", "Late (W)")
  )

p_2k <- ggplot(pca_df, aes(PC1, PC2, color = Tissue, shape = Stage)) +
  geom_point(size = 5, stroke = 1.5) +
  geom_text_repel(aes(label = group), color = "black", size = 3, fontface = "bold", box.padding = 0.5) +
  scale_color_manual(values = c("ChP" = "#1B519C", "Parenchyma" = "#A00021")) +
  labs(
    x = paste0("PC1 (", pc_var[1], "%)"),
    y = paste0("PC2 (", pc_var[2], "%)"),
    title = "PCA of Tissue-Time Dynamics",
    color = "Tissue Type",
    shape = "Developmental Stage"
  ) +
  theme_classic(base_size = 6) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right")
ggsave("results/Figure_2K.pdf", plot = p_2k, width = 7, height = 6)

# --- Figure 2L: Metacell-level signature correlation ---
metacell_df <- result_list[["All"]]@meta.data %>%
  group_by(mc_id) %>%
  summarise(
    Microglia_signature = mean(Microglia_signature, na.rm = TRUE),
    HLA_signature = mean(HLA_signature, na.rm = TRUE),
    group = names(which.max(table(group))),
    .groups = "drop"
  ) %>%
  filter(group != "Microglia precursor")

p_2l <- ggplot(metacell_df, aes(x = HLA_signature, y = Microglia_signature)) +
  geom_point(aes(fill = group, shape = group), alpha = 0.85, size = 2.5, stroke = 0, color = "transparent") +
  scale_fill_manual(values = sub6_mm_colors) +
  scale_shape_manual(values = c(21, 22, 24, 25)) +
  geom_smooth(method = "lm", color = "black", fill = "lightgrey") +
  stat_cor(method = "spearman", label.x = 0.2, label.y = 2.35, size = 4.5) +
  labs(x = "HLA Signature", y = "Microglia Signature", fill = "Celltype", shape = "Celltype") +
  theme_classic(base_size = 12) +
  theme(text = element_text(face = "bold"), legend.position = "right")
ggsave("results/Figure_2L.pdf", plot = p_2l, width = 7, height = 6)