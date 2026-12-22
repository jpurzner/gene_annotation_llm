# Step 5: Generate publication UMAP figure with ggforce mark_hull style.
# Usage: Rscript R/05_umap_figure.R --config path/to/config.yaml

suppressPackageStartupMessages({
  library(optparse); library(ggforce); library(ggrepel); library(scales)
})
source("R/utils.R")
source("R/features.R")
if (!requireNamespace("concaveman", quietly = TRUE))
  stop("The cluster outlines need the 'concaveman' package: install.packages('concaveman')")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"))))
cfg <- load_config(opt$config)
fg <- cfg$figure

csv <- out_path(cfg, "combined_annotations.csv")
if (!file.exists(csv)) stop("Run --step merge first (missing ", csv, ")")
combined <- read.csv(csv, stringsAsFactors = FALSE, na.strings = c("NA", ""))
# Label genes by their current symbol; the input symbol may be retired
umap_df <- combined %>% dplyr::filter(!is.na(cluster)) %>%
  dplyr::mutate(cluster_f = factor(cluster),
    label_symbol = ifelse(is_blank(current_symbol), gene_symbol, current_symbol))
if (nrow(umap_df) == 0) stop("No clustered genes to plot")
K <- max(umap_df$cluster)
n_left_out <- nrow(combined) - nrow(umap_df)

centroids <- umap_df %>% dplyr::group_by(cluster) %>%
  dplyr::summarise(x = median(UMAP1), y = median(UMAP2), n = n(), .groups = "drop")

# Only the cell types in figure.label_cell_types are named. The cell types an
# LLM reports come from whatever papers exist on a gene (often cancer or immune
# studies), so the most common one says little about where it acts in the study.
label_cells <- as.character(unlist(fg$label_cell_types))
unknown <- setdiff(label_cells, names(CELL_TERMS))
if (length(unknown) > 0)
  stop("figure.label_cell_types: unknown cell type(s) ", paste(unknown, collapse = ", "),
    ". Use names from: ", paste(names(CELL_TERMS), collapse = ", "))
LABEL_CELLS <- CELL_TERMS[label_cells]

# The first of LABEL_CELLS (listed most specific first, e.g. granule neuron
# before neuron) reported for at least 10% of the cluster's genes, with its
# share of the cluster. Nothing if none reaches 10%.
cell_share <- function(sub) {
  if (length(LABEL_CELLS) == 0) return(NULL)
  hits <- colMeans(term_matrix(sub$cell_types, LABEL_CELLS, ""))
  if (!any(hits >= 0.1)) return(NULL)
  top <- which(hits >= 0.1)[1]
  paste0(names(LABEL_CELLS)[top], " (", round(100 * hits[[top]]), "%)")
}

# Build hull-label descriptions from the most common terms in the cluster
build_label <- function(sub) {
  share <- function(x, n) {
    x <- x[!is_blank(x) & !grepl("unknown|not (well )?characteri[sz]ed|uncharacteri[sz]ed|^none", x, ignore.case = TRUE)]
    top <- head(sort(table(x), decreasing = TRUE), n)
    if (length(top) > 0) paste0(names(top), " (", round(100 * top / nrow(sub)), "%)")
  }
  terms <- function(col) unlist(lapply(col, function(x) unique(split_list(x))))
  top <- c(share(sub$protein_class[!sub$protein_class %in% UNINFORMATIVE_CLASSES], 2),
    cell_share(sub), share(terms(sub$pathways), 1))
  if (length(top) == 0) "Mixed" else paste(top, collapse = "\n")
}

hull_annot <- centroids %>%
  dplyr::mutate(cluster_id = paste0("Cl", cluster, " (n=", n, ")"),
    label = sapply(cluster, function(cl)
      build_label(umap_df %>% dplyr::filter(cluster == cl))))

umap_df <- umap_df %>% dplyr::left_join(
  hull_annot %>% dplyr::select(cluster, cluster_id, label), by = "cluster")

# Example genes per cluster
is_predicted <- function(g) grepl("^(Gm[0-9]+|[0-9]{4}[A-Z][0-9]+Rik|BC[0-9]+|LOC[0-9]+)$", g)
examples <- list()
for (cl in 1:K) {
  sub <- umap_df %>% dplyr::filter(cluster == cl)
  ct <- centroids[centroids$cluster == cl, ]
  sub$dist <- sqrt((sub$UMAP1 - ct$x)^2 + (sub$UMAP2 - ct$y)^2)
  sub$pred <- sapply(sub$label_symbol, is_predicted)
  picked <- sub %>% dplyr::filter(!pred, !is.na(one_line_summary),
    nchar(one_line_summary) > 30) %>%
    dplyr::arrange(dist) %>% dplyr::slice_head(n = fg$n_examples_per_cluster)
  if (nrow(picked) < fg$n_examples_per_cluster) {
    more <- sub %>% dplyr::filter(!gene_symbol %in% picked$gene_symbol) %>%
      dplyr::arrange(dist) %>% dplyr::slice_head(n = fg$n_examples_per_cluster - nrow(picked))
    picked <- rbind(picked, more)
  }
  examples[[cl]] <- picked %>% dplyr::select(gene = label_symbol, UMAP1, UMAP2, cluster)
}
examples_df <- do.call(rbind, examples)

# Add user-specified highlight genes
hl <- cfg$figure$highlight_genes
if (length(hl) > 0) {
  hl_df <- umap_df %>% dplyr::filter(gene_symbol %in% hl | label_symbol %in% hl) %>%
    dplyr::select(gene = label_symbol, UMAP1, UMAP2, cluster)
  examples_df <- rbind(examples_df, hl_df) %>% dplyr::distinct(gene, .keep_all = TRUE)
}

# Color palettes
pal_clusters <- scales::hue_pal()(K)
names(pal_clusters) <- as.character(1:K)
# One colour per class for the most common classes. Beyond about 14, colours stop
# being tellable apart, so rarer classes share the grey of "other".
CLASS_COLORS <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628", "#F781BF",
  "#17BECF", "#E6C200", "#1B4F72", "#8BC34A", "#7B241C", "#B39DDB", "#00695C")
common <- names(sort(table(umap_df$protein_class[umap_df$protein_class != "other"]), decreasing = TRUE))
lumped <- length(common) > length(CLASS_COLORS)
common <- head(common, length(CLASS_COLORS))
rest <- if (lumped) "other / rarer classes" else "other"
umap_df$class_shown <- factor(ifelse(umap_df$protein_class %in% common, umap_df$protein_class, rest),
  c(common, rest))
PC_COLORS <- setNames(c(CLASS_COLORS[seq_along(common)], "grey72"), c(common, rest))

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
  geom_point(aes(color = class_shown), size = 3.0, alpha = 0.85) +
  geom_text_repel(data = examples_df, aes(x = UMAP1, y = UMAP2, label = gene),
    size = fg$font_sizes$gene_text, color = "grey10", fontface = "bold",
    bg.color = "white", bg.r = 0.15, force = 3, force_pull = 0.5,
    box.padding = 0.3, point.padding = 0.15,
    min.segment.length = Inf, max.overlaps = Inf, seed = 42,
    inherit.aes = FALSE) +
  scale_fill_manual(values = pal_clusters, guide = "none") +
  labs(caption = if (n_left_out > 0) paste(n_left_out,
    "genes without enough information to cluster are not shown")) +
  scale_color_manual(values = PC_COLORS, name = "Protein class") +
  coord_cartesian(xlim = c(x_range[1] - x_pad, x_range[2] + x_pad),
                  ylim = c(y_range[1] - y_pad, y_range[2] + y_pad), clip = "off") +
  guides(color = guide_legend(override.aes = list(size = 8, alpha = 1), ncol = 1)) +
  theme_void(base_size = 24) +
  theme(plot.margin = margin(60, 60, 60, 60, "pt"),
        legend.position = "right",
        plot.caption = element_text(size = fg$font_sizes$legend_text),
        legend.text = element_text(size = fg$font_sizes$legend_text),
        legend.title = element_text(size = fg$font_sizes$legend_title, face = "bold"),
        legend.key.size = unit(1.6, "cm"),
        legend.key.spacing.y = unit(0.3, "cm"))

ggsave(out_path(cfg, "umap.pdf"), p, width = fg$width_in, height = fg$height_in)
cat("Saved:", out_path(cfg, "umap.pdf"), "\n")
