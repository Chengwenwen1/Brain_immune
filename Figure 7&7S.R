# Figure 7&S7
# eg: Tree shrew (Pia & ChP) upstream & plotting script
# Figure S7B: UMAP, stacked proportion barplot, marker DotPlot
# Figure 7B: Lymphoid (B / T / ILC3) donut charts per tissue

library(Seurat)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tibble)
library(ggplot2)
library(patchwork)
library(data.table)
library(ggrepel)

options(future.globals.maxSize = 10 * 1024^3)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

base_dir <- "~/Project/Brain/data/data-jiaqi/treeshrew/rds"


#  Load & CCA integration (Pia + ChP)
load_sample <- function(path, project_name) {
  obj <- readRDS(path)
  CreateSeuratObject(
    counts = GetAssayData(obj, assay = "RNA", slot = "counts"),
    project = project_name,
    min.cells = 0,
    min.features = 100
  )
}

pia_merge <- merge(
  load_sample(file.path(base_dir, "26010626_pia_1_5/pia_1_5_seurat.rds"), "Pia"),
  y = load_sample(file.path(base_dir, "26010626_pia_2_5/pia_2_5_seurat.rds"), "Pia"),
  add.cell.ids = c("Pia1", "Pia2")
)

chp_merge <- merge(
  load_sample(file.path(base_dir, "26010626_chp_1_5/chp_1_5_seurat.rds"), "ChP"),
  y = load_sample(file.path(base_dir, "26010626_chp_2_5/chp_2_5_seurat.rds"), "ChP"),
  add.cell.ids = c("ChP1", "ChP2")
)

obj_list <- lapply(list(Pia = pia_merge, ChP = chp_merge), function(x) {
  x %>%
    NormalizeData(verbose = FALSE) %>%
    FindVariableFeatures(nfeatures = 3000, verbose = FALSE)
})

features <- SelectIntegrationFeatures(object.list = obj_list, nfeatures = 3000)
anchors <- FindIntegrationAnchors(object.list = obj_list, anchor.features = features, reduction = "cca", dims = 1:30)
treethrew <- IntegrateData(anchorset = anchors, dims = 1:30)


# Upstream: Doublet removal, QC & clustering
DefaultAssay(treethrew) <- "RNA"
treethrew$percent.mt <- PercentageFeatureSet(treethrew, pattern = "^MT-")

treethrew <- subset(
  treethrew,
  subset = 
    nCount_RNA > 200 & nCount_RNA < 20000 &
    percent.mt < 5.0
)

DefaultAssay(treethrew) <- "integrated"
treethrew <- treethrew %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(verbose = FALSE) %>%
  FindNeighbors(dims = 1:25, verbose = FALSE) %>%
  FindClusters(resolution = 0.2, verbose = FALSE) %>%
  RunUMAP(dims = 1:25, verbose = FALSE)


# saveRDS(treethrew, file.path(base_dir, "pia_chp_inte.RDS"))


# 3. Shared palettes, markers & cell-type orders
cell_levels <- c("Mac", "Micro", "Mono", "DC", "B", "T", "ILC3", "pro")
lymphoid_levels <- c("B", "T", "ILC3")

mycol_all2 <- c(
  "Mac"   = "#87BBA5",
  "Micro" = "#B64846",
  "Mono"  = "#FBA083",
  "DC"    = "#5FA0CA",
  "B"     = "#587C63",
  "T"     = "#B09C85",
  "ILC3"  = "#FFA21E",
  "pro"   = "#D3BF61"
)

big.marker <- unique(c(
  "MRC1", "DAB2", "C3", "P2RY12", "SALL1", "LYZ", "CD14", "FCGR3A",
  "CLEC10A", "CD1C", "MS4A1", "CD19", "CD3D", "CD3E",
  "KIT", "IL7R", "CCR6", "IL23R", "RORC", "IL17A", "IL17F",
  "CD34", "PRSS57"
))


# 4. Figure S7B: UMAP, stacked proportion barplot, marker DotPlot

treethrew$sub.cluster <- factor(as.character(treethrew$sub.cluster), levels = cell_levels)

p_s7b_umap <- DimPlot(
  treethrew,
  reduction = "umap",
  group.by = "sub.cluster",
  cols = mycol_all2,
  label = TRUE,
  repel = TRUE
) +
  labs(title = paste0(ncol(treethrew), " treeshrew cells")) +
  theme_classic()
ggsave("results/Figure_S7B_UMAP.pdf", plot = p_s7b_umap, width = 7, height = 6)

prop_df <- treethrew@meta.data %>%
  filter(!is.na(sub.cluster)) %>%
  count(orig.ident, sub.cluster, name = "n") %>%
  group_by(orig.ident) %>%
  mutate(Freq = n / sum(n)) %>%
  ungroup() %>%
  mutate(sub.cluster = factor(sub.cluster, levels = cell_levels))

p_s7b_bar <- ggplot(prop_df, aes(x = orig.ident, y = Freq, fill = sub.cluster)) +
  geom_col(width = 0.5, color = NA) +
  scale_fill_manual(values = mycol_all2, drop = FALSE) +
  labs(x = NULL, y = "Proportion", fill = NULL) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("results/Figure_S7B_barplot.pdf", plot = p_s7b_bar, width = 6, height = 6)

DefaultAssay(treethrew) <- "RNA"
treethrew$sub.cluster <- factor(as.character(treethrew$sub.cluster), levels = rev(cell_levels))

p_s7b_dot <- DotPlot(
  treethrew,
  features = big.marker,
  group.by = "sub.cluster",
  cluster.idents = FALSE
) +
  scale_color_gradient(low = "white", high = "#67000D") +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    text = element_text(size = 12, face = "bold"),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black")
  )
ggsave("results/Figure_S7B_dotplot.pdf", plot = p_s7b_dot, width = 10, height = 6)


# Figure 7B: Lymphoid (B / T / ILC3) donut charts per tissue
# Relative composition of B, T and ILC3 cells
# among lymphoid cells in each tissue.
donut_df <- treethrew@meta.data %>%
  filter(sub.cluster %in% lymphoid_levels) %>%
  count(orig.ident, sub.cluster, name = "Count") %>%
  group_by(orig.ident) %>%
  mutate(
    Percent = Count / sum(Count) * 100,
    Label = ifelse(Percent > 2, sprintf("%.1f%%", Percent), ""),
    Celltype = factor(sub.cluster, levels = lymphoid_levels)
  ) %>%
  ungroup()

donut_plots <- lapply(unique(donut_df$orig.ident), function(tissue_name) {
  sub_df <- filter(donut_df, orig.ident == tissue_name)
  total_cells <- sum(sub_df$Count)

  ggplot(sub_df, aes(x = 2, y = Count, fill = Celltype)) +
    geom_col(color = "white", width = 1) +
    coord_polar(theta = "y") +
    xlim(0.5, 2.5) +
    annotate("text", x = 0.5, y = 0, label = total_cells, size = 6) +
    geom_text(aes(label = Label), position = position_stack(vjust = 0.5), size = 3) +
    scale_fill_manual(values = mycol_all2, drop = FALSE) +
    labs(fill = "Celltype", title = tissue_name) +
    theme_void() +
    theme(legend.position = "right", plot.title = element_text(hjust = 0.5))
})

p_7b <- wrap_plots(donut_plots)
ggsave("results/Figure_7B_donut.pdf", plot = p_7b, width = 10, height = 5)






# Figure 7G & S7G: Cross-species spatial profile PCA & trajectories

library(tidyverse)
library(data.table)
library(ggrepel)

dir.create("results", showWarnings = FALSE, recursive = TRUE)

species_order <- c("Human", "Monkey", "Tree shrew", "Mouse", "Rat")

species_cols <- c(
  "Human"      = "#C65D5D",
  "Monkey"     = "#E5A04B",
  "Tree shrew" = "#4C9A83",
  "Mouse"      = "#648CB8",
  "Rat"        = "#9477B5"
)

sp_cols <- c(
  "1" = "#3B6FB6", "2" = "#6FA6D8", "3" = "#4C9A83",
  "4" = "#91BFA5", "5" = "#E5A04B", "6" = "#D47A55",
  "7" = "#B66A83", "8" = "#9477B5", "9" = "#777777"
)

stage_order <- list(
  "Human"      = c("10PCW", "13PCW", "15PCW", "17PCW", "22PCW", "adult"),
  "Monkey"     = c("Fetus_4M", "P0", "P15"),
  "Tree shrew" = c("E28", "E34", "E40", "P3", "1year-losshead", "1year-losstail"),
  "Mouse"      = c("E17.5", "P0", "P3", "P7", "P14", "P56-Stomach", "P56-back"),
  "Rat"        = c("E20", "P0", "P3", "P7", "P14")
)

exclude_stages <- c(
  "adult-human", "1year-losshead-treeshrew", "1year-losstail-treeshrew",
  "P56-Stomach-mouse", "P56-back-mouse"
)

# Parse sample names and SP indices into tidy metadata
parse_species_stage <- function(df) {
  df %>%
    mutate(
      species = case_when(
        str_detect(sample, regex("human", ignore.case = TRUE))      ~ "Human",
        str_detect(sample, regex("monkey", ignore.case = TRUE))     ~ "Monkey",
        str_detect(sample, regex("tree.?shrew", ignore.case = TRUE)) ~ "Tree shrew",
        str_detect(sample, regex("mouse", ignore.case = TRUE))      ~ "Mouse",
        str_detect(sample, regex("rat", ignore.case = TRUE))        ~ "Rat"
      ),
      stage = str_remove(sample, regex("-(human|monkey|tree.?shrew|mouse|rat)$", ignore.case = TRUE)),
      SP_num = as.integer(str_extract(SP, "\\d+")),
      rank = map2_int(species, stage, ~ match(.y, stage_order[[.x]]))
    )
}

# Load matrix and compute within-sample z-scores
dat_raw <- fread("～/chengwenwen/project/Brain/data/CA_SP_PCA.txt") %>%
  tibble::column_to_rownames("stage")

mat <- as.matrix(dat_raw)
storage.mode(mat) <- "numeric"

row_sds <- apply(mat, 1, sd, na.rm = TRUE)
mat_z <- sweep(
  sweep(mat, 1, rowMeans(mat, na.rm = TRUE), "-"),
  1,
  ifelse(row_sds == 0, 1, row_sds),
  "/"
)

# Figure 7G: Species-level PCA on mean z-scored SP1-SP9 profiles
species_mat <- as.data.frame(mat_z) %>%
  rownames_to_column("sample") %>%
  pivot_longer(-sample, names_to = "SP", values_to = "value") %>%
  parse_species_stage() %>%
  filter(!is.na(species), !is.na(SP_num)) %>%
  group_by(species, SP) %>%
  summarise(mean_val = mean(value, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = SP, values_from = mean_val) %>%
  mutate(species = factor(species, levels = species_order)) %>%
  arrange(species) %>%
  tibble::column_to_rownames("species") %>%
  as.matrix()

pca_species <- prcomp(species_mat, center = TRUE, scale. = FALSE)
var_exp <- round(pca_species$sdev^2 / sum(pca_species$sdev^2) * 100, 1)

pca_df <- as.data.frame(pca_species$x[, 1:2]) %>%
  rownames_to_column("species") %>%
  mutate(
    PC1 = -PC1,
    species = factor(species, levels = species_order)
  )

p_7g <- ggplot(pca_df, aes(x = PC1, y = PC2, color = species, shape = species)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_point(size = 4.5) +
  geom_text_repel(aes(label = species), fontface = "bold", size = 4, show.legend = FALSE) +
  scale_color_manual(values = species_cols) +
  scale_shape_manual(values = c(16, 17, 18, 15, 8)) +
  labs(
    x = paste0("PC1 (", var_exp[1], "%)"),
    y = paste0("PC2 (", var_exp[2], "%)"),
    title = "Species-level PCA (mean)"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none", aspect.ratio = 1)

ggsave("results/Figure_7G.pdf", plot = p_7g, width = 6, height = 6)

# Figure S7G: Developmental delta trajectories relative to earliest rank
sp_delta <- as.data.frame(mat) %>%
  rownames_to_column("sample") %>%
  filter(!sample %in% exclude_stages) %>%
  pivot_longer(-sample, names_to = "SP", values_to = "value") %>%
  parse_species_stage() %>%
  filter(!is.na(species), !is.na(rank), !is.na(SP_num)) %>%
  group_by(species, SP_num) %>%
  mutate(delta = value - mean(value[rank == min(rank)], na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(
    species = factor(species, levels = species_order),
    region = if_else(SP_num <= 4, "SP1-SP4", "SP5-SP9")
  )

p_s7g <- ggplot(sp_delta, aes(x = rank, y = delta, color = factor(SP_num), group = interaction(species, SP_num))) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey70") +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  facet_grid(region ~ species, scales = "free_x") +
  scale_color_manual(values = sp_cols, name = "SP") +
  labs(
    title = "Developmental Changes of each SP",
    x = "Developmental Samples",
    y = expression(Delta * " relative to initial sample")
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

ggsave("results/Figure_S7G_trajectory.pdf", plot = p_s7g, width = 12, height = 6)