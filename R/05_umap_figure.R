# Step 5: Generate publication UMAP figure with ggforce mark_hull style.
# Usage: Rscript R/05_umap_figure.R --config path/to/config.yaml

suppressMessages({
  library(optparse); library(tidyverse); library(ggforce)
  library(ggrepel); library(scales)
})
source("R/utils.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"))))
cfg <- load_config(opt$config)

combined <- read.csv(out_path(cfg, "combined_annotations.csv"), stringsAsFactors = FALSE)
K <- as.integer(cfg$clustering$k)
fg <- cfg$figure

umap_df <- combined %>% dplyr::filter(!is.na(UMAP1), cluster > 0) %>%
  dplyr::mutate(cluster_f = factor(cluster))

centroids <- umap_df %>% dplyr::group_by(cluster) %>%
  dplyr::summarise(x = median(UMAP1), y = median(UMAP2), n = n(), .groups = "drop")

# Build hull-label descriptions from agent terms
build_label <- function(sub) {
  pcs <- sort(table(sub$protein_class), decreasing = TRUE)
  pcs <- pcs[!names(pcs) %in% c("other", "NA", "")]
  cells <- sort(table(unlist(strsplit(paste(sub$cell_types, collapse = "; "), "; "))),
    decreasing = TRUE)
  cells <- cells[!names(cells) %in% c("NA", "")]
  pws <- sort(table(unlist(strsplit(paste(sub$pathways, collapse = "; "), "; "))),
    decreasing = TRUE)
  pws <- pws[!names(pws) %in% c("NA", "")]
  top <- character()
  if (length(pcs) > 0) top <- c(top, paste0(names(pcs)[1:min(2, length(pcs))],
    " (", round(100 * pcs[1:min(2, length(pcs))] / nrow(sub)), "%)"))
  if (length(cells) > 0) top <- c(top, paste0(names(cells)[1],
    " cells (", round(100 * cells[1] / nrow(sub)), "%)"))
  if (length(pws) > 0) top <- c(top, paste0(names(pws)[1],
    " (", round(100 * pws[1] / nrow(sub)), "%)"))
  if (length(top) == 0) "Mixed / Other" else paste(top, collapse = "\n")
}

hull_annot <- centroids %>%
  dplyr::mutate(cluster_id = paste0("Cl", cluster, " (n=", n, ")"),
    label = sapply(cluster, function(cl)
      build_label(umap_df %>% dplyr::filter(cluster == cl))))

umap_df <- umap_df %>% dplyr::left_join(
  hull_annot %>% dplyr::select(cluster, cluster_id, label), by = "cluster")

umap_df$protein_class[is.na(umap_df$protein_class)] <- "other"

# Example genes per cluster
is_predicted <- function(g) grepl("^(Gm[0-9]+|[0-9]{4}[A-Z][0-9]+Rik|BC[0-9]+|LOC[0-9]+)$", g)
examples <- list()
for (cl in 1:K) {
  sub <- umap_df %>% dplyr::filter(cluster == cl)
  ct <- centroids[centroids$cluster == cl, ]
  sub$dist <- sqrt((sub$UMAP1 - ct$x)^2 + (sub$UMAP2 - ct$y)^2)
  sub$pred <- sapply(sub$gene_symbol, is_predicted)
  picked <- sub %>% dplyr::filter(!pred, !is.na(one_line_summary),
    nchar(one_line_summary) > 30) %>%
    dplyr::arrange(dist) %>% dplyr::slice_head(n = fg$n_examples_per_cluster)
  if (nrow(picked) < fg$n_examples_per_cluster) {
    more <- sub %>% dplyr::filter(!gene_symbol %in% picked$gene_symbol) %>%
      dplyr::arrange(dist) %>% dplyr::slice_head(n = fg$n_examples_per_cluster - nrow(picked))
    picked <- rbind(picked, more)
  }
  examples[[cl]] <- picked %>% dplyr::select(gene = gene_symbol, UMAP1, UMAP2, cluster)
}
examples_df <- do.call(rbind, examples)

# Add user-specified highlight genes
hl <- cfg$figure$highlight_genes
if (length(hl) > 0) {
  hl_df <- umap_df %>% dplyr::filter(gene_symbol %in% hl) %>%
    dplyr::select(gene = gene_symbol, UMAP1, UMAP2, cluster)
  examples_df <- rbind(examples_df, hl_df) %>% dplyr::distinct(gene, .keep_all = TRUE)
}

# Color palettes
pal_clusters <- scales::hue_pal()(K)
names(pal_clusters) <- as.character(1:K)
PC_COLORS <- c("ion channel" = "#E41A1C", "transporter" = "#377EB8", "GPCR" = "#4DAF4A",
  "receptor" = "#984EA3", "kinase" = "#FF7F00", "transcription factor" = "#A65628",
  "enzyme" = "#F781BF", "structural protein" = "#999999", "adhesion molecule" = "#66C2A5",
  "scaffold/adaptor" = "#FC8D62", "secreted factor" = "#8DA0CB",
  "GTPase/regulator" = "#E78AC3", "channel regulator" = "#A6D854",
  "ECM protein" = "#FFD92F", "ubiquitin ligase" = "#E5C494",
  "protease" = "#B3B3B3", "phosphatase" = "#FDDAEC", "motor protein" = "#CBD5E8",
  "other" = "grey80")

# Padding so labels go to the sides
x_range <- range(umap_df$UMAP1); y_range <- range(umap_df$UMAP2)
x_pad <- 0.55 * diff(x_range); y_pad <- 0.10 * diff(y_range)

p <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2)) +
  ggforce::geom_mark_hull(
    aes(fill = cluster_f, group = cluster, label = cluster_id, description = label),
    colour = "grey40", linewidth = 0.5, alpha = 0.22,
    expand = unit(4, "mm"), radius = unit(4, "mm"), concavity = 2,
    label.fontsize = c(fg$font_sizes$hull_label, fg$font_sizes$hull_description),
    label.fontface = c("bold", "italic"),
    label.margin = margin(4, 5, 4, 5, "mm"),
    label.colour = "grey10",
    label.buffer = unit(8, "mm"),
    label.width = unit(fg$label_width_mm, "mm"),
    label.minwidth = unit(fg$label_width_mm - 30, "mm"),
    con.colour = "grey40", con.size = 0.7,
    con.cap = unit(2, "mm"), con.type = "elbow") +
  geom_point(aes(color = protein_class), size = 3.0, alpha = 0.85) +
  geom_text_repel(data = examples_df, aes(x = UMAP1, y = UMAP2, label = gene),
    size = fg$font_sizes$gene_text, color = "grey10", fontface = "bold",
    bg.color = "white", bg.r = 0.15, force = 3, force_pull = 0.5,
    box.padding = 0.3, point.padding = 0.15,
    min.segment.length = Inf, max.overlaps = Inf, seed = 42,
    inherit.aes = FALSE) +
  scale_fill_manual(values = pal_clusters, guide = "none") +
  scale_color_manual(values = PC_COLORS, name = "Protein class") +
  coord_cartesian(xlim = c(x_range[1] - x_pad, x_range[2] + x_pad),
                  ylim = c(y_range[1] - y_pad, y_range[2] + y_pad), clip = "off") +
  guides(color = guide_legend(override.aes = list(size = 8, alpha = 1), ncol = 1)) +
  theme_void(base_size = 24) +
  theme(plot.margin = margin(60, 60, 60, 60, "pt"),
        legend.position = "right",
        legend.text = element_text(size = fg$font_sizes$legend_text),
        legend.title = element_text(size = fg$font_sizes$legend_title, face = "bold"),
        legend.key.size = unit(1.6, "cm"),
        legend.key.spacing.y = unit(0.3, "cm"))

ggsave(out_path(cfg, "umap.pdf"), p, width = fg$width_in, height = fg$height_in)
cat("Saved:", out_path(cfg, "umap.pdf"), "\n")
