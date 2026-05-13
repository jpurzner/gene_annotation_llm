# Step 4: Merge agent batch results, cluster, and build the Excel output.
# Usage: Rscript R/04_merge_and_excel.R --config path/to/config.yaml

suppressMessages({
  library(optparse)
  library(tidyverse)
  library(openxlsx)
  library(uwot)
  library(irlba)
  library(cluster)
})
source("R/utils.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"))))
cfg <- load_config(opt$config)

genes <- read_gene_list(cfg)
batch_dir <- file.path(cfg$study$out_dir, paste0("batches_", cfg$study$name))

# ---- Parse all batch result TSVs ----
batch_files <- list.files(batch_dir, pattern = "batch_[0-9]+_results\\.tsv$",
  full.names = TRUE)
if (length(batch_files) == 0)
  stop("No batch results found in ", batch_dir,
    "\nRun the agent step first (python/run_agents.py or manual).")

merged <- do.call(rbind, lapply(batch_files, parse_batch_tsv))
merged <- merged[!duplicated(merged$gene) & !is.na(merged$gene) & merged$gene != "", ]
cat("Merged genes:", nrow(merged), "/", nrow(genes), "\n")

# ---- Citation table from PMID assignments ----
pmid_path <- out_path(cfg, "pmid_assignments.rds")
abs_path <- out_path(cfg, "abstracts_raw.rds")
have_pubmed <- file.exists(pmid_path) && file.exists(abs_path)

cite_df <- data.frame(gene = merged$gene, n_pmids_total = 0, n_pmids_tier1 = 0,
  tier1_pmids = "", pubmed_urls = "", tier1_top_titles = "",
  stringsAsFactors = FALSE)

if (have_pubmed) {
  pmid_assign <- readRDS(pmid_path)
  abs_raw <- readRDS(abs_path)

  cite_list <- lapply(merged$gene, function(sym) {
    pdf <- pmid_assign[[sym]]
    if (is.null(pdf) || nrow(pdf) == 0)
      return(list(pmids_all = "", urls_all = "", tier1_pmids = "",
        tier1_titles = "", n_pmids = 0, n_tier1 = 0))
    t1 <- pdf$pmid[grepl("^Tier1", pdf$tier)]
    titles <- character()
    for (p in head(t1, 3)) {
      art <- abs_raw[[p]]
      if (!is.null(art) && !is.null(art$title)) {
        year <- ifelse(is.null(art$year) || is.na(art$year), "", paste0(" (", art$year, ")"))
        titles <- c(titles, paste0("[PMID:", p, "] ", art$title, year))
      }
    }
    list(pmids_all = paste(pdf$pmid, collapse = "; "),
      urls_all = paste0("https://pubmed.ncbi.nlm.nih.gov/", pdf$pmid, "/", collapse = "; "),
      tier1_pmids = paste(t1, collapse = "; "),
      tier1_titles = paste(titles, collapse = " | "),
      n_pmids = nrow(pdf), n_tier1 = length(t1))
  })

  cite_df$n_pmids_total <- sapply(cite_list, "[[", "n_pmids")
  cite_df$n_pmids_tier1 <- sapply(cite_list, "[[", "n_tier1")
  cite_df$tier1_pmids <- sapply(cite_list, "[[", "tier1_pmids")
  cite_df$pubmed_urls <- sapply(cite_list, "[[", "urls_all")
  cite_df$tier1_top_titles <- sapply(cite_list, "[[", "tier1_titles")
}

# ---- Build feature matrix from agent columns for clustering ----
agent <- merged
agent$protein_class[!agent$protein_class %in% PROTEIN_CLASSES] <- "other"
pc_mat <- model.matrix(~ 0 + factor(agent$protein_class, levels = PROTEIN_CLASSES))
colnames(pc_mat) <- paste0("PC:", PROTEIN_CLASSES); rownames(pc_mat) <- agent$gene

multi_label <- function(col, terms, prefix) {
  m <- matrix(0, nrow = length(col), ncol = length(terms))
  colnames(m) <- paste0(prefix, terms)
  for (i in seq_along(col)) {
    if (!is.na(col[i]) && col[i] != "NA") for (j in seq_along(terms))
      if (grepl(terms[j], col[i], ignore.case = TRUE)) m[i, j] <- 1
  }
  m
}

LOC_TERMS  <- c("plasma membrane","synapse","nucleus","cytoplasm","mitochondria",
                "ER","Golgi","axon","dendrite","growth cone","extracellular")
TISS_TERMS <- c("brain","cerebellum","cortex","hippocampus","spinal cord","retina",
                "heart","muscle","kidney","liver","lung","bone","pancreas","intestine")
CELL_TERMS <- c("granule neuron","Purkinje","interneuron","astrocyte","oligodendrocyte",
                "neuron","neural progenitor","microglia","endothelial","epithelial",
                "macrophage","cardiomyocyte","fibroblast","stem cell")
PW_TERMS   <- c("Wnt","Hedgehog","Notch","TGF","MAPK","PI3K","cAMP","Calcium",
                "NF-kB","JAK/STAT","Hippo")

loc_mat   <- multi_label(agent$subcellular, LOC_TERMS, "Loc:");   rownames(loc_mat) <- agent$gene
tiss_mat  <- multi_label(agent$tissues,    TISS_TERMS, "Tiss:");  rownames(tiss_mat) <- agent$gene
cell_mat  <- multi_label(agent$cell_types, CELL_TERMS, "Cell:");  rownames(cell_mat) <- agent$gene
pw_mat    <- multi_label(agent$pathways,    PW_TERMS,  "PW:");    rownames(pw_mat)   <- agent$gene

mat <- cbind(pc_mat, loc_mat, tiss_mat, cell_mat, pw_mat)
mat <- mat[, apply(mat, 2, var) > 0]

# ---- UMAP + k-means ----
K <- as.integer(cfg$clustering$k)
set.seed(42)
n_pcs <- min(50, ncol(mat) - 1, nrow(mat) - 1)
pca <- prcomp_irlba(mat, n = n_pcs, center = TRUE, scale. = FALSE)
umap_res <- umap(pca$x, n_neighbors = cfg$clustering$umap_n_neighbors,
  min_dist = cfg$clustering$umap_min_dist, metric = "cosine",
  n_components = 2, n_epochs = 500, spread = 2.0)
km <- kmeans(umap_res, centers = K, nstart = 50, iter.max = 300)
sil <- round(mean(silhouette(km$cluster, dist(umap_res))[, 3]), 3)
cat("k =", K, "  silhouette =", sil, "\n")

umap_df <- data.frame(gene = rownames(mat),
  UMAP1 = umap_res[, 1], UMAP2 = umap_res[, 2],
  cluster = km$cluster, stringsAsFactors = FALSE)

# ---- Combined output ----
combined <- genes %>%
  dplyr::left_join(umap_df, by = c("gene_symbol" = "gene")) %>%
  dplyr::left_join(merged, by = c("gene_symbol" = "gene")) %>%
  dplyr::left_join(cite_df, by = c("gene_symbol" = "gene"))

write.csv(combined, out_path(cfg, "combined_annotations.csv"), row.names = FALSE)
write.csv(umap_df, out_path(cfg, "umap_coords.csv"), row.names = FALSE)

# ---- Excel ----
wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#4472C4", fontColour = "white",
  halign = "center", border = "Bottom", wrapText = TRUE)
ws <- createStyle(wrapText = TRUE, valign = "top")
hyper <- createStyle(fontColour = "#0563C1", textDecoration = "underline",
  wrapText = TRUE, valign = "top")

# Sheet 1 — gene annotations
addWorksheet(wb, "Gene Annotations")
s1_cols <- c("gene_symbol", "ortholog", "protein_class", "molecular_action",
  "one_line_summary", "cluster", "n_pmids_total", "n_pmids_tier1",
  "tier1_top_titles", "tier1_pmids", "pubmed_urls",
  "key_substrates", "subcellular", "tissues", "cell_types", "pathways",
  "ko_phenotype", "ko_severity", "neural_phenotype", "cerebellar_evidence",
  "cancer_types", "cancer_role", "neuro_disease", "differentiation_role")
s1 <- combined %>% dplyr::select(any_of(s1_cols)) %>% dplyr::arrange(cluster, gene_symbol)
writeData(wb, "Gene Annotations", s1)
addStyle(wb, "Gene Annotations", hs, rows = 1, cols = 1:ncol(s1))
addStyle(wb, "Gene Annotations", ws, rows = 2:(nrow(s1) + 1),
  cols = which(colnames(s1) %in% c("molecular_action", "one_line_summary",
    "tier1_top_titles", "tier1_pmids", "pubmed_urls", "key_substrates",
    "tissues", "cell_types", "pathways", "ko_phenotype")),
  gridExpand = TRUE, stack = TRUE)
if ("pubmed_urls" %in% colnames(s1))
  addStyle(wb, "Gene Annotations", hyper, rows = 2:(nrow(s1) + 1),
    cols = which(colnames(s1) == "pubmed_urls"), gridExpand = TRUE, stack = TRUE)
freezePane(wb, "Gene Annotations", firstRow = TRUE, firstCol = TRUE)
setRowHeights(wb, "Gene Annotations", rows = 2:(nrow(s1) + 1), heights = 70)

# Sheet 2 — cluster summaries
addWorksheet(wb, "Cluster Summaries")
cs <- data.frame(
  Cluster = 1:K,
  N = sapply(1:K, function(cl) sum(combined$cluster == cl, na.rm = TRUE)),
  Top_classes = sapply(1:K, function(cl) {
    sub <- combined %>% dplyr::filter(cluster == cl, !is.na(protein_class))
    if (nrow(sub) == 0) return("NA")
    tc <- sort(table(sub$protein_class), decreasing = TRUE)
    paste(paste0(names(tc)[1:min(3, length(tc))], " (",
      tc[1:min(3, length(tc))], ")"), collapse = "; ")
  }),
  stringsAsFactors = FALSE)
writeData(wb, "Cluster Summaries", cs)
addStyle(wb, "Cluster Summaries", hs, rows = 1, cols = 1:ncol(cs))

# Sheet 3 — config snapshot
addWorksheet(wb, "Run Info")
info <- data.frame(
  Setting = c("study", "species", "n_genes", "k", "silhouette",
    "n_pubmed_genes", "n_tier1_genes"),
  Value = c(cfg$study$name, cfg$study$species, nrow(genes), K, sil,
    sum(cite_df$n_pmids_total > 0), sum(cite_df$n_pmids_tier1 > 0)),
  stringsAsFactors = FALSE)
writeData(wb, "Run Info", info)
addStyle(wb, "Run Info", hs, rows = 1, cols = 1:ncol(info))

saveWorkbook(wb, out_path(cfg, "annotations.xlsx"), overwrite = TRUE)
cat("Saved:", out_path(cfg, "annotations.xlsx"), "\n")
cat("Saved: combined_annotations + umap_coords CSVs\n")
cat("\n=== Step 4 done ===\n")
