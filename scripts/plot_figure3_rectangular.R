#!/usr/bin/env Rscript
# Rectangular ML tree for EV-D68 Figure 3

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else getwd()

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
})

tree_file <- file.path(out_dir, "evd68_7samples_ml.treefile")
meta_file <- file.path(out_dir, "reference_metadata.csv")

tree <- read.tree(tree_file)
if ("AY426531.1" %in% tree$tip.label) {
  tree <- root(tree, outgroup = "AY426531.1", resolve.root = TRUE)
}

meta <- read.csv(meta_file, stringsAsFactors = FALSE, check.names = FALSE)

sample_info <- data.frame(
  label = c("SH5", "SH11", "SH17", "SH19", "SH24", "SH26", "SH29"),
  status = c(
    "Symptomatic", "Symptomatic", "Symptomatic", "Symptomatic",
    "Symptomatic", "Symptomatic", "Asymptomatic"
  ),
  month = c("2024-05", "2024-11", "2024-07", "2024-05", "2024-10", "2024-07", "2024-06"),
  cov4 = c(77.20, 91.98, 88.07, 72.70, 78.84, 93.30, 71.47),
  stringsAsFactors = FALSE
)

tip_df <- data.frame(label = tree$tip.label, stringsAsFactors = FALSE)
tip_df <- merge(tip_df, meta, by.x = "label", by.y = "Sequence_ID", all.x = TRUE, sort = FALSE)
tip_df <- merge(tip_df, sample_info, by = "label", all.x = TRUE, sort = FALSE)
tip_df <- tip_df[match(tree$tip.label, tip_df$label), ]

tip_df$group <- ifelse(!is.na(tip_df$status), tip_df$status, "Reference")
tip_df$display <- ifelse(
  !is.na(tip_df$status),
  sprintf("%s (%s, 4x: %.1f%%)", tip_df$label, tip_df$month, tip_df$cov4),
  paste(tip_df$label, tip_df$Genotype, tip_df$Country_Region, tip_df$Year, sep = " | ")
)
tip_df$face <- ifelse(tip_df$group == "Reference", "plain", "bold")
tip_df$lab_size <- ifelse(tip_df$group == "Reference", 2.15, 3.15)
tip_df$lab_color <- ifelse(
  tip_df$group == "Symptomatic", "#B2182B",
  ifelse(tip_df$group == "Asymptomatic", "#2166AC", "#6E6E6E")
)

parse_support <- function(x) {
  parts <- unlist(strsplit(as.character(x), "/"))
  nums <- suppressWarnings(as.numeric(parts))
  nums[!is.na(nums)]
}

n_tip <- length(tree$tip.label)
study_tips <- sample_info$label
node_keep <- integer(0)
node_labels <- character(0)

if (!is.null(tree$node.label)) {
  for (i in seq_along(tree$node.label)) {
    node_id <- n_tip + i
    lab <- tree$node.label[[i]]
    nums <- parse_support(lab)
    if (length(nums) == 0 || any(nums < 80)) {
      next
    }
    desc <- extract.clade(tree, node_id)$tip.label
    is_study_ancestor <- any(desc %in% study_tips)
    clade_size <- length(desc)
    branch_len <- tree$edge.length[tree$edge[, 2] == node_id]
    if (length(branch_len) == 0) {
      branch_len <- 0
    }
    # Keep major backbone nodes and nodes leading to study samples.
    if (is_study_ancestor || clade_size >= 8 || branch_len >= 0.008) {
      node_keep <- c(node_keep, node_id)
      node_labels <- c(node_labels, lab)
    }
  }
}

p <- ggtree(tree, layout = "rectangular", size = 0.38, color = "#3A3A3A") %<+% tip_df

p <- p +
  geom_tiplab(
    aes(label = display, color = group, fontface = face, size = lab_size),
    align = TRUE,
    linetype = "dotted",
    linesize = 0.18,
    offset = 0.0015,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = c(
      Symptomatic = "#B2182B",
      Asymptomatic = "#2166AC",
      Reference = "#6E6E6E"
    )
  ) +
  scale_size_identity() +
  geom_tippoint(
    data = subset(p$data, isTip & group == "Symptomatic"),
    color = "#B2182B",
    shape = 16,
    size = 2.4
  ) +
  geom_tippoint(
    data = subset(p$data, isTip & group == "Asymptomatic"),
    color = "#2166AC",
    shape = 18,
    size = 3.4
  )

if (length(node_keep) > 0) {
  node_plot <- p$data[p$data$node %in% node_keep, , drop = FALSE]
  node_plot$support <- tree$node.label[node_plot$node - n_tip]
  p <- p +
    geom_label(
      data = node_plot,
      aes(x = branch, y = y, label = support),
      size = 1.85,
      color = "#222222",
      fill = "white",
      label.size = 0,
      label.padding = unit(0.04, "lines"),
      vjust = -0.35,
      hjust = 1.08
    )
}

# Dummy points for a readable legend
legend_df <- data.frame(
  group = factor(
    c("Symptomatic study sample", "Asymptomatic study sample (SH29)", "Background reference"),
    levels = c("Symptomatic study sample", "Asymptomatic study sample (SH29)", "Background reference")
  )
)

p <- p +
  geom_treescale(fontsize = 3.1, linesize = 0.45, offset = 1.6, width = 0.01) +
  theme_tree2() +
  theme(
    plot.margin = margin(12, 18, 18, 10),
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 8.5, color = "#444444"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 9)
  ) +
  labs(
    title = "EV-D68 whole-genome maximum-likelihood phylogeny",
    subtitle = paste(
      "Rectangular tree rooted on AY426531.1 Fermon.",
      "Node labels: SH-aLRT/UFBoot, shown only for key nodes with both supports >= 80.",
      "Study samples use 4x N-masked measured consensus sequences."
    )
  ) +
  xlim(0, max(p$data$x, na.rm = TRUE) * 1.55)

# Add legend using an inset-like ggplot annotation via cowplot-free overlay:
# draw colored points as caption text is already in subtitle; add explicit legend grobs.
p <- p +
  annotate(
    "point",
    x = max(p$data$x, na.rm = TRUE) * 0.02,
    y = -1.8,
    shape = 16,
    size = 2.6,
    color = "#B2182B"
  ) +
  annotate(
    "text",
    x = max(p$data$x, na.rm = TRUE) * 0.035,
    y = -1.8,
    label = "Symptomatic study sample",
    hjust = 0,
    size = 3.0,
    color = "#B2182B"
  ) +
  annotate(
    "point",
    x = max(p$data$x, na.rm = TRUE) * 0.28,
    y = -1.8,
    shape = 18,
    size = 3.4,
    color = "#2166AC"
  ) +
  annotate(
    "text",
    x = max(p$data$x, na.rm = TRUE) * 0.295,
    y = -1.8,
    label = "Asymptomatic SH29",
    hjust = 0,
    size = 3.0,
    color = "#2166AC"
  ) +
  annotate(
    "text",
    x = max(p$data$x, na.rm = TRUE) * 0.48,
    y = -1.8,
    label = "Gray labels: background references",
    hjust = 0,
    size = 3.0,
    color = "#6E6E6E"
  ) +
  coord_cartesian(clip = "off", ylim = c(-2.6, n_tip + 1.2))

pdf_file <- file.path(out_dir, "Figure3_evd68_rectangular.pdf")
png_file <- file.path(out_dir, "Figure3_evd68_rectangular.png")
ggsave(pdf_file, p, width = 13.8, height = 18.0, units = "in")
ggsave(png_file, p, width = 13.8, height = 18.0, units = "in", dpi = 300)

support_out <- data.frame(
  node = node_keep,
  support = node_labels,
  stringsAsFactors = FALSE
)
write.csv(
  support_out,
  file.path(out_dir, "figure3_labeled_nodes.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cat("Wrote", pdf_file, "\n")
cat("Wrote", png_file, "\n")
cat("Labeled nodes:", length(node_keep), "\n")
