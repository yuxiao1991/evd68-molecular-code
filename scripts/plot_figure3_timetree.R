#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else getwd()
tree <- read.tree(file.path(out_dir, "timetree_clean.nwk"))
meta_file <- file.path(out_dir, "reference_metadata.csv")
if (!file.exists(meta_file)) {
  meta_file <- file.path(out_dir, "..", "..", "data", "reference_metadata.csv")
}
meta <- read.csv(
  meta_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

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
    if (length(nums) == 0 || any(nums < 80)) next
    desc <- extract.clade(tree, node_id)$tip.label
    branch_len <- tree$edge.length[tree$edge[, 2] == node_id]
    if (length(branch_len) == 0) branch_len <- 0
    if (any(desc %in% study_tips) || length(desc) >= 8 || branch_len >= 2) {
      node_keep <- c(node_keep, node_id)
      node_labels <- c(node_labels, lab)
    }
  }
}

root_year <- 1962.996201
p <- ggtree(tree, layout = "rectangular", size = 0.38, color = "#3A3A3A") %<+% tip_df
p <- p +
  geom_tiplab(
    aes(label = display, color = group, fontface = face, size = lab_size),
    align = TRUE,
    linetype = "dotted",
    linesize = 0.18,
    offset = 0.8,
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

xmax <- max(p$data$x, na.rm = TRUE)
year_breaks <- c(1970, 1980, 1990, 2000, 2010, 2020)
p <- p +
  theme_tree2() +
  scale_x_continuous(
    name = "Collection year",
    breaks = year_breaks - root_year,
    labels = year_breaks,
    limits = c(0, xmax * 1.42)
  ) +
  theme(
    plot.margin = margin(12, 18, 18, 10),
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 8.2, color = "#444444"),
    axis.title.x = element_text(size = 10),
    axis.text.x = element_text(size = 8)
  ) +
  labs(
    title = "EV-D68 whole-genome time-calibrated phylogeny",
    subtitle = paste(
      "Rectangular time tree rooted on AY426531.1 Fermon.",
      "X axis is collection year.",
      "Node labels: SH-aLRT/UFBoot from the maximum-likelihood tree.",
      "Study samples use 4x N-masked consensus sequences."
    )
  ) +
  annotate("point", x = xmax * 0.02, y = -1.8, shape = 16, size = 2.6, color = "#B2182B") +
  annotate("text", x = xmax * 0.035, y = -1.8, label = "Symptomatic study sample", hjust = 0, size = 3.0, color = "#B2182B") +
  annotate("point", x = xmax * 0.34, y = -1.8, shape = 18, size = 3.4, color = "#2166AC") +
  annotate("text", x = xmax * 0.36, y = -1.8, label = "Asymptomatic SH29", hjust = 0, size = 3.0, color = "#2166AC") +
  annotate("text", x = xmax * 0.58, y = -1.8, label = "Gray labels: background references", hjust = 0, size = 3.0, color = "#6E6E6E") +
  coord_cartesian(clip = "off", ylim = c(-2.6, n_tip + 1.2))

pdf_file <- file.path(out_dir, "Figure_3.pdf")
png_file <- file.path(out_dir, "Figure_3.png")
ggsave(pdf_file, p, width = 13.8, height = 18.0, units = "in")
ggsave(png_file, p, width = 13.8, height = 18.0, units = "in", dpi = 300)
cat("Wrote", pdf_file, "\n")
cat("Wrote", png_file, "\n")
