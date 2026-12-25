library(Seurat)
library(ggplot2)
library(dplyr)
library(pheatmap)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid)
library(ImageGP)
library(ggExtra)
library(ggrepel)
library(patchwork)
library(monocle3)
library(Biobase)

dir.create("results", showWarnings = FALSE, recursive = TRUE)

celltype_colors <- c(
  "Mac"            = "#4995A7",
  "Mac progenitor" = "#6D597A",
  "AFP+Mac"        = "#6FA9AF",
  "ACY3+Mac"       = "#A8DADC",
  "Microglia"      = "#B64846",
  "Mono"           = "#8DA9A1",
  "cDC1"           = "#CFE8F3",
  "cDC2"           = "#6BAED6",
  "pDC"            = "#2171B5",
  "Neutrophil"     = "#E4B9A4",
  "Mast cell"      = "#F781BF",
  "MK"             = "#BBAED1",
  "Osteoclast"     = "#FDD08A"
)
celltype_order <- c(
  "Osteoclast", "Mast cell", "MK",
  "pDC", "cDC1", "cDC2", "Neutrophil", "Mono",
  "Mac", "ACY3+Mac", "AFP+Mac", "Mac progenitor",
  "Microglia"
)

sub6_mm_colors <- c(
  "Mac"                 = "#4995A7",
  "Mac progenitor"      = "#6D597A",
  "Microglia precursor" = "#D7A49E",
  "Microglia_neg"       = "#F7C9A3",
  "Microglia_HLAlow"    = "#E76F51",
  "Microglia_HLAhigh"   = "#9E2A1E"
)
sub6_mm_order <- names(sub6_mm_colors)

# --- Figure S2A: UMAP of myeloid cell populations ---
mmdata <- readRDS("~/Project/Brain/data/mm/mmdata_all_anno_2.RDS")
mmdata$group <- factor(mmdata$group, levels = celltype_order)

p_s2a <- DimPlot(
  object = mmdata,
  reduction = "mcumap",
  group.by = "group",
  cols = celltype_colors,
  order = TRUE,
  pt.size = 0.1,
  label = FALSE
) + theme_classic() + labs(x = NULL, y = NULL, color = NULL)
ggsave("results/Figure_S2A.pdf", plot = p_s2a, width = 7, height = 6)

# --- Figure S2D: Marker gene heatmap ---
sub6_mm <- readRDS("~/Project/Brain/data/mm/mmobj_anno.RDS")
sub6_mm$group <- factor(sub6_mm$group, levels = sub6_mm_order)

deg_all <- FindAllMarkers(sub6_mm, only.pos = TRUE, min.pct = 0, logfc.threshold = 0)
top_genes_s2d <- deg_all %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5) %>%
  pull(gene) %>%
  unique()

mat_avg <- AverageExpression(sub6_mm, features = top_genes_s2d, group.by = "group", assays = "RNA", slot = "data")$RNA
mat_avg <- mat_avg[, sub6_mm_order, drop = FALSE]
mat_scale <- pmin(pmax(t(scale(t(mat_avg))), -2), 2)
mat_scale[is.na(mat_scale)] <- 0

anno_col <- data.frame(Group = colnames(mat_scale), row.names = colnames(mat_scale))
p_s2d <- pheatmap(
  mat_scale,
  breaks = seq(-2, 2, length.out = 101),
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  cluster_rows = FALSE, cluster_cols = FALSE,
  border_color = "grey90", gaps_col = 2,
  annotation_col = anno_col, annotation_colors = list(Group = sub6_mm_colors),
  angle_col = 90, legend = TRUE, fontsize = 10, fontsize_row = 9, fontsize_col = 9
)
pdf("results/Figure_S2D.pdf", width = 7, height = 9)
grid.newpage()
grid.draw(p_s2d$gtable)
dev.off()

# --- Figure S2E: Microglia CNS vs. ChP scatter-volcano with marginal density ---
sub6_deg <- subset(sub6_mm, group %in% c("Microglia_neg", "Microglia_HLAlow", "Microglia_HLAhigh"))
sub6_deg$newgroup <- ifelse(sub6_deg$group == "Microglia_neg", "Microglia_CNS", "Microglia_ChP")

avg_exp <- AverageExpression(sub6_deg, group.by = "newgroup", assays = "RNA")$RNA
deg_tbl <- FindMarkers(
  sub6_deg, group.by = "newgroup", ident.1 = "Microglia_CNS",
  min.pct = 0.25, logfc.threshold = 0.25, only.pos = FALSE
) %>%
  mutate(gene = rownames(.)) %>%
  cbind(log2(avg_exp[rownames(.), ] + 1)) %>%
  filter(!grepl("^MT-", gene), gene != "FTL") %>%
  mutate(
    level = case_when(
      p_val_adj < 0.05 & avg_log2FC >= 0.5  ~ "Microglia_CNS_UP",
      p_val_adj < 0.05 & avg_log2FC <= -0.5 ~ "Microglia_ChP_UP",
      TRUE                                   ~ "NoSig"
    ),
    level = factor(level, levels = c("NoSig", "Microglia_CNS_UP", "Microglia_ChP_UP"))
  )

top_deg <- deg_tbl %>%
  filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.5) %>%
  group_by(level) %>%
  slice_max(order_by = abs(avg_log2FC), n = 10)

p_vol <- sp_scatterplot(
  deg_tbl,
  xvariable = "Microglia_ChP", yvariable = "Microglia_CNS",
  color_variable = "level",
  color_variable_order = c("Microglia_CNS_UP", "Microglia_ChP_UP", "NoSig"),
  manual_color_vector = c("#003472", "#F9906F", "grey")
) +
  coord_fixed(1) +
  labs(x = "Microglia_ChP", y = "Microglia_CNS") +
  geom_text_repel(data = top_deg, aes(label = gene), color = "black", size = 3, segment.color = "black", show.legend = FALSE) +
  theme(legend.title = element_blank(), legend.position = c(1.2, 1.1), text = element_text(size = 12, face = "bold"))

p_s2e <- ggMarginal(p_vol, type = "density", margins = "both", groupColour = TRUE, groupFill = TRUE)
pdf("results/Figure_S2E.pdf", width = 8, height = 7)
print(p_s2e)
dev.off()

# --- Figure S2G: Signature module score UMAP (ChP vs. Non-ChP) ---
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

plot_sig_umap <- function(obj, tag) {
  fp <- FeaturePlot(
    obj,
    features = c("Microglia_signature", "HLA_signature"),
    cols = c("#4575B4", "#D73027"),
    order = TRUE, pt.size = 2.8, raster = TRUE, min.cutoff = "q10"
  ) & NoAxes() & theme(plot.title = element_text(size = 10, face = "bold"))
  fp[[1]] + ggtitle(paste0("Microglia Signature (", tag, ")")) |
    fp[[2]] + ggtitle(paste0("HLA Signature (", tag, ")"))
}

p_s2g <- plot_sig_umap(result_list[["ChP"]], "ChP") / plot_sig_umap(result_list[["nonChP"]], "Non-ChP")
ggsave("results/Figure_S2G.pdf", plot = p_s2g, width = 10, height = 8)

# --- Figure S2H: Pseudotime smoothed expression matrix & heatmap ---
modulated_genes <- readRDS("~/Project/Brain/data/mm/pseudotime.genes.RDS")
genes <- rownames(subset(modulated_genes, q_value == 0 & morans_I > 0.15))

cell_order <- order(pseudotime(cds))
gene_idx <- match(genes, rownames(rowData(cds)))
keep_genes <- !is.na(gene_idx)

pt_matrix <- t(apply(exprs(cds)[gene_idx[keep_genes], cell_order, drop = FALSE], 1, function(x) {
  sm <- smooth.spline(x, df = 3)$y
  (sm - mean(sm)) / sd(sm)
}))
rownames(pt_matrix) <- genes[keep_genes]
colnames(pt_matrix) <- colnames(cds)[cell_order]

anno_meta <- if (exists("tmp.use")) tmp.use@meta.data else result_list[["All"]]@meta.data
anno <- anno_meta[
  colnames(pt_matrix),
  c("slingshot_pseudotime", "monocle3_pseudotime", "CytoTRACE", "day", "group", "Tissue")
]
anno$group <- factor(anno$group, levels = c("Microglia precursor", "Microglia_HLAhigh", "Microglia_HLAlow", "Microglia_neg"))
anno$Tissue <- factor(anno$Tissue, levels = c("ChP", "Head", "Parenchyma"))

make_ramp <- function(x, cols) colorRamp2(as.numeric(quantile(x, c(0, 0.5, 1), na.rm = TRUE)), cols)

ha <- HeatmapAnnotation(
  Monocle3  = anno$monocle3_pseudotime,
  Slingshot = anno$slingshot_pseudotime,
  CytoTRACE = anno$CytoTRACE,
  Day       = anno$day,
  Group     = anno$group,
  Tissue    = anno$Tissue,
  col = list(
    Monocle3  = make_ramp(anno$monocle3_pseudotime, c("darkgreen", "white", "darkred")),
    Slingshot = make_ramp(anno$slingshot_pseudotime, c("navy", "gold", "red")),
    CytoTRACE = make_ramp(anno$CytoTRACE, c("purple", "white", "orange")),
    Day       = make_ramp(anno$day, c("skyblue", "white", "firebrick")),
    Group     = c("Microglia_neg" = "#F7C9A3", "Microglia_HLAlow" = "#E76F51", "Microglia_HLAhigh" = "#9E2A1E", "Microglia precursor" = "#D7A49E"),
    Tissue    = c("ChP" = "#F39B7F", "Head" = "#8491B4", "Parenchyma" = "#91D1C2")
  ),
  show_annotation_name = TRUE,
  annotation_name_gp = gpar(fontsize = 10, fontface = "bold"),
  simple_anno_size = unit(0.4, "cm")
)

ht_s2h <- Heatmap(
  pt_matrix,
  name = "z-score",
  col = colorRamp2(seq(-2, 2, length.out = 11), rev(brewer.pal(11, "Spectral"))),
  top_annotation = ha,
  km = 3,
  cluster_rows = TRUE, cluster_row_slices = FALSE, cluster_columns = FALSE,
  row_title_rot = 0, show_row_names = TRUE, show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 6)
)

pdf("results/Figure_S2H.pdf", width = 10, height = 12)
draw(ht_s2h)
dev.off()