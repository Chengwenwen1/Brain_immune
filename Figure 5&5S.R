# Load required packages
library(Seurat)
library(ggplot2)

# Load objects 
brain_noimmune <- readRDS("~/Project/Brain/data/brain_non_immune.Rds")
brain_immune   <- readRDS("~/Project/Brain/data/brain_immune.Rds")

# Merge and normalize expression data
brainplus <- merge(brain_immune, brain_noimmune)
brainplus <- NormalizeData(brainplus, normalization.method = "LogNormalize")

# Figure S5A
genes <- c(
  "AREG", "IL4I1", "JAG1", "IL17A", "IL17F", "EGFR", "SOX2", "IL17RA", "IL17RB",
  "IL17RC", "IL17RD", "IL17RE", "NOTCH1", "NOTCH2", "NOTCH3"
)
alllevels2 <- c(
  "HSPC", "Neutrophil", "MK", "Mast cell",
  "Mono", "Osteoclast",
  "Microglia", "Mac", "DC",
  "T", "B", "NK", "ILC3",
  "Neural", "Glia cells"
)
brainplus$group_big <- factor(brainplus$group_big, levels = alllevels2)

p <- DotPlot(
  brainplus,
  features = genes,
  cluster.idents = FALSE,
  group.by = "group_big"
) +
  scale_color_gradient(low = "white", high = "#67000D") +
  xlab("") + ylab("") +
  theme_bw() +
  theme(
    axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 0.5),
    text = element_text(size = 12, face = "bold")
  )
p

# Extract DotPlot data and redraw with capped scaled expression
dot_data <- p$data
dot_data$id <- factor(dot_data$id, levels = rev(alllevels2))
dot_data$features.plot <- factor(dot_data$features.plot, levels = genes, ordered = TRUE)
dot_data$avg.exp.scaled[dot_data$avg.exp.scaled > 1] <- 1
dot_data$avg.exp.scaled[dot_data$avg.exp.scaled < -1] <- -1

p1 <- ggplot(dot_data, aes(x = features.plot, y = id, fill = avg.exp.scaled, size = pct.exp)) +
  geom_point(shape = 21, color = "lightgrey") +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0
  ) +
  xlab("") + ylab("") +
  theme_bw() +
  theme(
    axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 0.5),
    text = element_text(size = 12, face = "bold")
  )
p1

# Save Figure S5A as PDF
ggsave("Figure_S5A.pdf", plot = p1, width = 8, height = 6)


 
# Figure 5A
genes_sub  <- c("AREG", "IL17A", "EGFR", "IL17RA", "IL17RB", "IL17RC", "IL17RD", "IL17RE")
groups_sub <- c("Glia cells", "Neural", "ILC3")

dot_data_sub <- subset(dot_data, features.plot %in% genes_sub & id %in% groups_sub)
dot_data_sub$id <- factor(dot_data_sub$id, levels = groups_sub)
dot_data_sub$features.plot <- factor(dot_data_sub$features.plot, levels = genes_sub, ordered = TRUE)

p_sub <- ggplot(dot_data_sub, aes(x = features.plot, y = id, fill = avg.exp.scaled, size = pct.exp)) +
  geom_point(shape = 21, color = "lightgrey") +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0
  ) +
  labs(x = "", y = "", fill = "Scaled Exp", size = "Percent Exp") +
  theme_bw() +
  theme(
    axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 0.5),
    text = element_text(size = 12, face = "bold")
  )
p_sub

# Save Figure 5A as PDF
ggsave("Figure_5A.pdf", plot = p_sub, width = 6, height = 3.5)