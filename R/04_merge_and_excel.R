# Step 4: Merge LLM results, cluster, and build the Excel output.
# Usage: Rscript R/04_merge_and_excel.R --config path/to/config.yaml [--allow-missing]

suppressPackageStartupMessages({
  library(optparse)
  library(openxlsx)
  library(uwot)
  library(cluster)
})
source("R/utils.R")
source("R/features.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"),
  make_option("--allow-missing", action = "store_true", default = FALSE, dest = "allow_missing",
    help = "Continue even if some genes have no LLM result"))))
cfg <- load_config(opt$config)
genes <- read_gene_list(cfg)
meta_cols <- metadata_columns(cfg, genes)
dir <- batch_dir(cfg)
for (f in c(file.path(dir, "manifest.csv"), out_path(cfg, "gene_info.csv")))
  if (!file.exists(f)) stop("Missing ", f, ". Run the earlier steps first.")
manifest <- readr::read_csv(file.path(dir, "manifest.csv"), col_types = readr::cols(.default = "c"))
info <- readr::read_csv(out_path(cfg, "gene_info.csv"), col_types = readr::cols(.default = "c"))
if (!setequal(info$gene_symbol, genes$gene_symbol))
  stop("The gene list has changed since --step fetch. Re-run from that step.")

# ---- Read the results belonging to the current batches ----
result_files <- file.path(dir, unique(manifest$results_file))
parsed <- lapply(result_files[file.exists(result_files)], parse_batch_tsv)
merged <- dplyr::bind_rows(lapply(parsed, `[[`, "rows"))
if (nrow(merged) == 0) stop("No usable LLM results in ", dir, ". Run python/run_agents.py first.")
rejected <- unlist(lapply(parsed, `[[`, "rejected"))
merged$gene <- manifest$gene_symbol[match(toupper(merged$gene), toupper(manifest$gene_symbol))]
merged <- merged[!is.na(merged$gene) & !duplicated(merged$gene), ]
merged[] <- lapply(merged, function(x) ifelse(is_blank(x), NA_character_, x))

missing <- setdiff(manifest$gene_symbol, merged$gene)
cat("LLM results:", nrow(merged), "/", nrow(manifest), "genes\n")
if (length(missing) > 0) {
  msg <- paste0(length(missing), " gene(s) have no valid result (", length(intersect(missing, rejected)),
    " because their row had the wrong number of cells): ", paste(head(missing, 20), collapse = ", "),
    if (length(missing) > 20) ", ...")
  if (!opt$allow_missing) stop(msg, "\nRe-run python/run_agents.py, or add --allow-missing to continue.")
  cat("WARNING:", msg, "\n")
}

# Values outside the allowed list are almost always a formatting slip
off_list <- !is.na(merged$protein_class) & !merged$protein_class %in% PROTEIN_CLASSES
fixed <- PROTEIN_CLASSES[match(tolower(merged$protein_class), tolower(PROTEIN_CLASSES))]
merged$protein_class[off_list] <- dplyr::coalesce(fixed[off_list], "other")
if (any(is.na(fixed) & off_list))
  cat("WARNING:", sum(is.na(fixed) & off_list), "protein_class value(s) not in the schema, set to 'other'\n")

ann <- info %>% dplyr::left_join(merged, by = c("gene_symbol" = "gene"))
no_result <- !ann$gene_symbol %in% merged$gene
ann$annotation_source <- dplyr::case_when(!no_result ~ "LLM",
  ann$gene_symbol %in% missing ~ "missing LLM result", TRUE ~ "no text available")
from_type <- ann$annotation_source == "no text available"
ann$protein_class[from_type] <- ifelse(ann$gene_type[from_type] %in% c("pseudogene", "non-coding RNA"),
  ann$gene_type[from_type], "uncharacterized")
ann$class_source <- ifelse(from_type, "gene type", ifelse(is.na(ann$protein_class), NA, "LLM"))
pseudo <- ann$gene_type %in% "pseudogene"
ann$protein_class[pseudo] <- "pseudogene"; ann$class_source[pseudo] <- "gene type"
if (!is.null(ann$uniprot_keywords)) {
  suggested <- class_from_keywords(ann$uniprot_keywords)
  rescue <- ann$protein_class %in% "other" & !is.na(suggested)
  ann$protein_class[rescue] <- suggested[rescue]
  ann$class_source[rescue] <- "UniProt keywords"
  if (any(rescue)) cat("Class taken from UniProt keywords for", sum(rescue), "gene(s) the LLM called 'other'\n")
}

# ---- Citations ----
url <- function(x) vapply(x, function(p) paste0("https://pubmed.ncbi.nlm.nih.gov/",
  split_list(p), "/", recycle0 = TRUE, collapse = "; "), "", USE.NAMES = FALSE)
count <- function(x) vapply(x, function(p) length(split_list(p)), 1L, USE.NAMES = FALSE)
ann$shown_pmids <- manifest$shown_pmids[match(ann$gene_symbol, manifest$gene_symbol)]
ann$n_papers_shown <- count(ann$shown_pmids)
ann$n_papers_cited <- count(ann$evidence_pmids)
ann$evidence_urls <- url(ann$evidence_pmids)
ann$evidence_titles <- NA_character_
papers_path <- out_path(cfg, "papers.rds")
ann$n_papers_found <- 0L
if (file.exists(papers_path)) {
  papers <- readRDS(papers_path)
  ann$n_papers_found <- as.integer(table(factor(papers$gene_symbol, ann$gene_symbol)))
  recs <- papers %>% dplyr::distinct(pmid, .keep_all = TRUE)
  ann$evidence_titles <- vapply(ann$evidence_pmids, function(p) {
    r <- recs[match(head(split_list(p), 5), recs$pmid), ]
    paste0("[PMID:", r$pmid, "] ", r$title, " (", r$year, ")", recycle0 = TRUE, collapse = " | ")
  }, "", USE.NAMES = FALSE)
}

# ---- Keep what the LLM read, one file per gene ----
# The text shown for the gene, then the answer it gave
text_dir <- file.path(cfg$study$out_dir, paste0("llm_text_", cfg$study$name))
unlink(text_dir, recursive = TRUE)
dir.create(text_dir)
bundles <- do.call(c, lapply(unique(manifest$batch_file), function(f) read_bundles(file.path(dir, f))))
ann$llm_text_file <- NA_character_
for (g in intersect(merged$gene, names(bundles))) {
  name <- paste0(gsub("[^A-Za-z0-9._-]", "_", g), ".txt")
  answer <- unlist(merged[merged$gene == g, AGENT_FIELDS[-1]])
  con <- file(file.path(text_dir, name), open = "wb")
  writeLines(enc2utf8(c("######## TEXT GIVEN TO THE LLM ########", "", bundles[[g]],
    "######## THE LLM'S ANNOTATION ########", "",
    paste0(names(answer), ": ", ifelse(is.na(answer), "NA", answer)), "",
    paste("Source batch:", manifest$batch_file[manifest$gene_symbol == g]))), con, useBytes = TRUE)
  close(con)
  ann$llm_text_file[ann$gene_symbol == g] <- file.path(basename(text_dir), name)
}

# ---- Cluster the genes that carry enough information ----
features <- build_features(ann, isTRUE(cfg$clustering$use_uniprot_keywords))
ann$not_clustered_because <- exclusion_reason(ann, features, cfg$clustering$min_features)
ann$not_clustered_because[ann$annotation_source == "missing LLM result"] <- "missing LLM result"
use <- is.na(ann$not_clustered_because)
cat("Clustering", sum(use), "genes; left out:", sum(!use), "\n")
if (any(!use)) print(table(reason = ann$not_clustered_because[!use]))

ann$cluster <- NA_integer_; ann$UMAP1 <- NA_real_; ann$UMAP2 <- NA_real_
K <- 0L; sil <- NA_real_
if (sum(use) >= 6) {
  mat <- features[use, , drop = FALSE]
  mat <- mat[, apply(mat, 2, var) > 0, drop = FALSE]
  n <- nrow(mat)
  K <- min(as.integer(cfg$clustering$k), max(2L, n %/% 5L))
  n_neighbors <- min(as.integer(cfg$clustering$umap_n_neighbors), n - 1L)
  if (K < cfg$clustering$k)
    cat("Only", n, "genes to cluster: using k =", K, "instead of", cfg$clustering$k, "\n")
  set.seed(42)
  pca <- prcomp(mat, center = TRUE, scale. = FALSE, rank. = min(50, n - 1, ncol(mat)))
  pcs <- pca$x[, pca$sdev[seq_len(ncol(pca$x))] > 1e-8, drop = FALSE]
  coords <- umap(pcs, n_neighbors = n_neighbors, min_dist = cfg$clustering$umap_min_dist,
    metric = "cosine", n_components = 2, n_epochs = 500, spread = 2.0)
  km <- kmeans(coords, centers = K, nstart = 50, iter.max = 300)
  sil <- round(mean(silhouette(km$cluster, dist(coords))[, 3]), 3)
  cat("k =", K, "  silhouette =", sil, "\n")
  ann$cluster[use] <- km$cluster; ann$UMAP1[use] <- coords[, 1]; ann$UMAP2[use] <- coords[, 2]
} else {
  cat("Fewer than 6 genes carry enough information to cluster: skipping clustering\n")
}

# ---- Combined output ----
# Metadata joins only now, after the LLM and the clustering are done with
combined <- ann %>% dplyr::left_join(
  genes %>% dplyr::select(gene_symbol, dplyr::all_of(setdiff(meta_cols, names(ann)))), by = "gene_symbol")
write.csv(combined, out_path(cfg, "combined_annotations.csv"), row.names = FALSE, na = "")

# ---- Excel ----
wb <- createWorkbook()
header <- createStyle(textDecoration = "bold", fgFill = "#4472C4", fontColour = "white",
  halign = "center", border = "Bottom", wrapText = TRUE)
wrap <- createStyle(wrapText = TRUE, valign = "top")
wide <- c("gene_name", "molecular_action", "one_line_summary", "evidence_titles", "evidence_urls",
  "ko_phenotype", "neural_phenotype", "uniprot_function")
add_sheet <- function(name, df, height = NULL) {
  addWorksheet(wb, name)
  writeData(wb, name, df, headerStyle = header)
  freezePane(wb, name, firstRow = TRUE, firstCol = TRUE)
  setColWidths(wb, name, cols = seq_along(df), widths = ifelse(names(df) %in% wide, 45, 16))
  if (nrow(df) > 0) {
    addStyle(wb, name, wrap, rows = 1 + seq_len(nrow(df)), cols = seq_along(df), gridExpand = TRUE)
    if ("llm_text_file" %in% names(df)) {
      # Relative links: they work as long as the folder stays beside the workbook
      has <- which(!is.na(df$llm_text_file))
      for (i in has) writeFormula(wb, name, startRow = i + 1, startCol = match("llm_text_file", names(df)),
        x = paste0('HYPERLINK("', df$llm_text_file[i], '", "open text")'))
    }
    if (!is.null(height)) setRowHeights(wb, name, rows = 1 + seq_len(nrow(df)), heights = height)
  }
}

columns <- c("gene_symbol", "current_symbol", "gene_name", "ortholog", "protein_class",
  "molecular_action", "one_line_summary", "cluster", meta_cols, "evidence_basis",
  "llm_text_file", "n_papers_found", "n_papers_shown", "n_papers_cited", "evidence_titles", "evidence_urls",
  "key_substrates", "subcellular", "tissues", "cell_types", "pathways", "ko_phenotype",
  "ko_severity", "neural_phenotype", "cerebellar_evidence", "cancer_types", "cancer_role",
  "neuro_disease", "differentiation_role", "gene_type", "symbol_status", "class_source",
  "annotation_source")
columns <- c(columns, setdiff(AGENT_FIELDS, c("gene", "evidence_pmids", columns)))
add_sheet("Gene Annotations", combined %>% dplyr::select(dplyr::any_of(columns)) %>%
  dplyr::arrange(cluster, gene_symbol), height = 70)

top_classes <- function(x) {
  t <- head(sort(table(x), decreasing = TRUE), 3)
  paste0(names(t), " (", t, ")", collapse = "; ")
}
add_sheet("Cluster Summaries", combined %>% dplyr::filter(!is.na(cluster)) %>%
  dplyr::group_by(cluster) %>% dplyr::summarise(n_genes = dplyr::n(),
    top_classes = top_classes(protein_class),
    pct_other = round(100 * mean(protein_class == "other")), .groups = "drop"))
add_sheet("Not Clustered", combined %>% dplyr::filter(is.na(cluster)) %>%
  dplyr::select(gene_symbol, current_symbol, gene_name, gene_type, not_clustered_because,
    protein_class, one_line_summary, dplyr::all_of(meta_cols), n_papers_found) %>%
  dplyr::arrange(not_clustered_because, gene_symbol))
add_sheet("Run Info", data.frame(
  setting = c("study", "species", "run date", "genes in list", "genes annotated by LLM",
    "genes missing an LLM result", "genes clustered", "genes not clustered", "k", "silhouette"),
  value = as.character(c(cfg$study$name, cfg$study$species, format(Sys.Date()), nrow(genes), nrow(merged),
    length(missing), sum(!is.na(combined$cluster)), sum(is.na(combined$cluster)), K, sil))))

xlsx <- out_path(cfg, "annotations.xlsx")
if (!isTRUE(saveWorkbook(wb, xlsx, overwrite = TRUE, returnValue = TRUE))) stop("Could not save ", xlsx)
cat("Saved:", text_dir, "\n")
cat("Saved:", xlsx, "\nSaved:", out_path(cfg, "combined_annotations.csv"), "\n=== Step 4 done ===\n")
