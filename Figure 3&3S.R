##Figure 3
# Note: Other variations of this chart (e.g., standard stacked bars,
# alternate grouping/ordering) can be generated using the same
# layout/styling pattern as in the Figure 1 or Figure 2 scripts.
library(Seurat)
library(dplyr)
library(ggplot2)

dir.create("results", showWarnings = FALSE, recursive = TRUE)
##data laoding
tbilc <- readRDS("~/Project/Brain/data/tbilc/tbilc_celltype.RDS")
##Figure 3J
# Compute per-tissue cell counts, cumulative x-axis spans, and y-axis percentage bounds
tissue_counts <- tbilc@meta.data %>%
  count(Tissue, group_big, name = "count") %>%
  group_by(Tissue) %>%
  mutate(tissue_total = sum(count)) %>%
  ungroup()

tissue_layout <- tissue_counts %>%
  distinct(Tissue, tissue_total) %>%
  arrange(Tissue) %>%
  mutate(
    xmax = cumsum(tissue_total),
    xmin = lag(xmax, default = 0),
    x_center = (xmin + xmax) / 2
  )

plot_df <- tissue_counts %>%
  left_join(tissue_layout, by = c("Tissue", "tissue_total")) %>%
  group_by(Tissue) %>%
  mutate(prop = count / tissue_total) %>%
  arrange(desc(group_big), .by_group = TRUE) %>%
  mutate(
    ymax = cumsum(prop) * 100,
    ymin = lag(ymax, default = 0)
  ) %>%
  ungroup()

p_3j <- ggplot(plot_df) +
  geom_rect(
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = group_big),
    color = "white",
    linewidth = 0.2
  ) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = tissue_layout$x_center,
    labels = tissue_layout$Tissue,
    sec.axis = sec_axis(
      ~ .,
      breaks = pretty(c(0, max(tissue_layout$xmax)))
    )
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    limits = c(0, 100),
    name = "Percentage of Cell Types (%)"
  ) +
  scale_fill_manual(values = mycol_all) +
  labs(x = NULL, fill = "Celltype") +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 12, color = "black", face = "bold", angle = 90, hjust = 1, vjust = 0.5),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    axis.text.y = element_text(size = 11, color = "black"),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

ggsave("results/Figure_3J.pdf", plot = p_3j, width = 8, height = 6)