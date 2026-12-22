# Shared utilities for the gene_annotation_llm pipeline.

suppressPackageStartupMessages({
  library(yaml)
  library(tidyverse)
})

# Outside a UTF-8 locale R writes a Greek beta as "<U+03B2>" in every output file
if (!l10n_info()[["UTF-8"]])
  for (loc in c("en_US.UTF-8", "C.UTF-8"))
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break

SCHEMA <- yaml::read_yaml("prompts/annotation_schema.yaml")
AGENT_FIELDS <- c("gene", vapply(SCHEMA$fields, `[[`, "", "name"))
PROTEIN_CLASSES <- Filter(function(f) f$name == "protein_class", SCHEMA$fields)[[1]]$values
UNINFORMATIVE_CLASSES <- SCHEMA$uninformative_classes

# Result files written before these columns existed are still accepted.
OPTIONAL_FIELDS <- c("evidence_basis", "evidence_pmids")

# ---- Config ----

CONFIG_DEFAULTS <- list(
  pubmed = list(max_papers_per_gene = 20, min_papers_before_synonyms = 3),
  agent = list(batch_size = 22, prompt_template = "prompts/agent_prompt_template.md",
    max_papers_in_prompt = 6, min_papers_in_prompt = 5, max_chars_per_abstract = 3000),
  clustering = list(k = 10, umap_n_neighbors = 15, umap_min_dist = 0.15,
    min_features = 3, use_uniprot_keywords = TRUE),
  # Cell types the cluster labels may name (names of CELL_TERMS in R/features.R)
  figure = list(label_cell_types = c("granule neuron", "Purkinje", "interneuron",
    "neural progenitor", "neuron", "astrocyte", "oligodendrocyte", "microglia")))

load_config <- function(path) {
  if (is.null(path)) stop("--config is required")
  if (!file.exists(path)) stop("Config file not found: ", path)
  cfg <- modifyList(CONFIG_DEFAULTS, yaml::read_yaml(path))
  for (key in list(c("study", "name"), c("study", "out_dir"), c("study", "species"),
                   c("input", "gene_list"), c("input", "symbol_column")))
    if (is.null(cfg[[key]])) stop("Config is missing ", paste(key, collapse = "."))
  if (!cfg$study$species %in% c("mouse", "human"))
    stop("study.species must be 'mouse' or 'human'")
  dir.create(cfg$study$out_dir, recursive = TRUE, showWarnings = FALSE)
  cfg
}

# <out_dir>/<name>_<study>.<ext>, e.g. annotations.xlsx -> annotations_mystudy.xlsx
out_path <- function(cfg, name) {
  file.path(cfg$study$out_dir, paste0(tools::file_path_sans_ext(name), "_",
    cfg$study$name, ".", tools::file_ext(name)))
}

batch_dir <- function(cfg) file.path(cfg$study$out_dir, paste0("batches_", cfg$study$name))

# ---- Small helpers ----

# TRUE where a value carries no information (NA, "", or a written-out "NA")
is_blank <- function(x) is.na(x) | trimws(x) %in% c("", "NA", "N/A")

# Split "a; b | c" into c("a", "b", "c")
split_list <- function(x, sep = ";|\\|") {
  if (length(x) == 0 || is_blank(x)) return(character())
  parts <- trimws(strsplit(x, sep)[[1]])
  parts[!is_blank(parts)]
}

read_tsv_chr <- function(path) {
  df <- readr::read_tsv(path, quote = "", col_types = readr::cols(.default = "c"),
    progress = FALSE)
  names(df) <- make.names(names(df))
  df
}

# ---- Gene list ----

# Read a gene list (CSV/TSV) with a configurable symbol column
read_gene_list <- function(cfg) {
  path <- cfg$input$gene_list
  symbol_col <- cfg$input$symbol_column
  if (!file.exists(path)) stop("Gene list not found: ", path)
  sep <- if (grepl("\\.(tsv|txt)$", path, ignore.case = TRUE)) "\t" else ","
  df <- read.table(path, sep = sep, header = TRUE, stringsAsFactors = FALSE,
    quote = "\"", comment.char = "", check.names = FALSE)
  if (!symbol_col %in% colnames(df))
    stop("symbol_column '", symbol_col, "' not in file. Available: ",
      paste(colnames(df), collapse = ", "))
  df$gene_symbol <- trimws(as.character(df[[symbol_col]]))
  ortholog_col <- cfg$input$ortholog_column
  df$ortholog <- if (!is.null(ortholog_col) && ortholog_col %in% colnames(df))
    trimws(as.character(df[[ortholog_col]])) else NA_character_
  df$ortholog[is_blank(df$ortholog)] <- NA_character_

  blank <- is_blank(df$gene_symbol)
  if (any(blank)) message("Dropping ", sum(blank), " row(s) with no gene symbol")
  df <- df[!blank, , drop = FALSE]
  dup <- duplicated(df$gene_symbol)
  if (any(dup)) message("Dropping ", sum(dup), " repeated gene symbol(s): ",
    paste(head(unique(df$gene_symbol[dup]), 10), collapse = ", "))
  df[!dup, , drop = FALSE]
}

# Metadata columns named in the config that exist in the gene list
metadata_columns <- function(cfg, genes) {
  cols <- unlist(cfg$input$metadata_columns)
  missing <- setdiff(cols, colnames(genes))
  if (length(missing) > 0)
    message("metadata_columns not in the gene list: ", paste(missing, collapse = ", "))
  intersect(cols, colnames(genes))
}

# ---- LLM text and results ----

# Split a batch file into the text block of each gene, named by symbol
read_bundles <- function(f) {
  lines <- readLines(f, warn = FALSE, encoding = "UTF-8")
  at <- grep("^========== GENE: .+ ==========$", lines)
  blocks <- Map(function(from, to) lines[from:to], at, c(at[-1] - 1, length(lines)))
  setNames(blocks, sub("^========== GENE: (.+) ==========$", "\\1", lines[at]))
}

# Read one results file. Columns are matched by header name. A row with the
# wrong number of cells is rejected, never padded: its values can sit under the
# wrong headings, and nothing in the row shows where the shift began.
# Returns list(rows = data.frame, rejected = genes on malformed rows).
parse_batch_tsv <- function(f) {
  lines <- readLines(f, warn = FALSE, encoding = "UTF-8")
  header_at <- which(startsWith(lines, "gene\t"))
  if (length(header_at) == 0) stop("No header row starting with 'gene' in ", f)
  cells <- strsplit(paste0(lines[header_at[1]:length(lines)], "\t."), "\t", fixed = TRUE)
  cells <- lapply(cells, function(x) trimws(x[-length(x)]))
  header <- cells[[1]]
  missing <- setdiff(AGENT_FIELDS, c(header, OPTIONAL_FIELDS))
  if (length(missing) > 0)
    stop("Missing column(s) in ", f, ": ", paste(missing, collapse = ", "))

  body <- cells[-1]
  body <- body[vapply(body, function(x) any(nzchar(x)) && !startsWith(x[1], "```"), TRUE)]
  ok <- lengths(body) == length(header)
  rows <- as.data.frame(matrix(as.character(unlist(body[ok])), ncol = length(header),
    byrow = TRUE, dimnames = list(NULL, header)), stringsAsFactors = FALSE)
  for (col in setdiff(OPTIONAL_FIELDS, header)) rows[[col]] <- rep(NA_character_, nrow(rows))
  list(rows = rows[, AGENT_FIELDS, drop = FALSE],
    rejected = vapply(body[!ok], `[[`, "", 1))
}
