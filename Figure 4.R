# Figure 4
# Note: Other variations of this chart (e.g., standard stacked bars,
# alternate grouping/ordering) can be generated using the same
# layout/styling pattern as in the Figure 1 or Figure 2 scripts.

library(data.table)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(grid)

dir.create("results", showWarnings = FALSE, recursive = TRUE)

# --- Figure 4E: 3x3 regional co-enrichment heatmap (ILC3 x HSPC) ---
df_counts <- fread("~/picb_data/project/ILC3_HSCcounts.csv", header = TRUE)
regions <- c("Rostral", "Dorsal", "Caudal")
common_times <- c("CS16", "CS17", "CS19")

# Compute mean relative abundance per region and developmental stage
space_profile <- melt(
  df_counts[Time %in% common_times],
  id.vars = c("Time", "group"),
  measure.vars = regions,
  variable.name = "Region",
  value.name = "Count"
)[
  , .(mean_count = mean(Count)), by = .(group, Time, Region)
][
  , relative_abundance := mean_count / sum(mean_count), by = .(group, Time)
][
  , .(final_abundance = mean(relative_abundance)), by = .(group, Region)
]

# Outer product of regional abundances across ILC3 and HSPC
mat_3x3 <- outer(
  space_profile[group == "ILC3"][match(regions, Region), final_abundance],
  space_profile[group == "HSPC"][match(regions, Region), final_abundance]
)
dimnames(mat_3x3) <- list(regions, regions)

p_4e <- pheatmap(
  mat_3x3,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  display_numbers = TRUE,
  number_format = "%.3f",
  border_color = "gray80",
  color = colorRampPalette(c("#FFFFFF", "#FEB24C", "#8a001c"))(100),
  angle_col = 0,
  main = "Co-enrichment score (ILC3 x HSPC)"
)

pdf("results/Figure_4E.pdf", width = 6, height = 5)
grid.newpage()
grid.draw(p_4e$gtable)
dev.off()

# --- Figure 4J: Trajectory of ILC3 and HSC/LMPP proportions ---
tbilc <- readRDS("~/Project/Brain/data/tbilc/tbilc_celltype.RDS")
meta_df <- tbilc@meta.data %>%
  mutate(group = ifelse(as.character(group) %in% c("LMPP", "HSC"), "HSC/LMPP", as.character(group)))

target_cells <- c("ILC3", "HSC/LMPP")
early_times <- c("CS13", "CS14", "CS15", "CS16", "CS18")
late_times <- c("CS21", "CS22", "CS23", "9W")
late_tissues <- c("Pia", "ChP")

# Early Head proportions
df_early_head <- meta_df %>%
  filter(Tissue == "Head", Time %in% early_times) %>%
  count(Time, group, name = "n") %>%
  group_by(Time) %>%
  mutate(Freq = n / sum(n) * 100) %>%
  ungroup() %>%
  filter(group %in% target_cells) %>%
  mutate(
    Tissue = "Head",
    Time = factor(Time, levels = early_times),
    group = factor(group, levels = target_cells)
  )

# Late Pia/ChP proportions (kept for downstream panels/comparison)
df_late_enrichment <- meta_df %>%
  filter(Tissue %in% late_tissues, Time %in% late_times) %>%
  count(Time, Tissue, group, name = "n") %>%
  group_by(Time, Tissue) %>%
  mutate(Freq = n / sum(n) * 100) %>%
  ungroup() %>%
  filter(group %in% target_cells) %>%
  mutate(
    Time = factor(Time, levels = late_times),
    Tissue = factor(Tissue, levels = late_tissues),
    group = factor(group, levels = target_cells)
  )

line_cols <- c("ILC3" = "#DE9A89", "HSC/LMPP" = "#4995A8")

p_4j <- ggplot(df_early_head, aes(x = Time, y = Freq, color = group, group = group)) +
  geom_line(linewidth = 1.2) +
  geom_point(aes(fill = group), size = 3.5, shape = 21, color = "white", stroke = 0.8) +
  facet_wrap(~ Tissue, ncol = 2, scales = "free_y") +
  scale_color_manual(values = line_cols) +
  scale_fill_manual(values = line_cols) +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  labs(title = "Early Enrichment in Head", x = "Time", y = NULL, color = "Cell type", fill = "Cell type") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, color = "black", size = 8.5, face = "bold"),
    axis.text.y = element_text(color = "black", face = "bold"),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.4),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.8),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "top",
    legend.title = element_text(face = "bold")
  )

ggsave("results/Figure_4J.pdf", plot = p_4j, width = 8, height = 6)