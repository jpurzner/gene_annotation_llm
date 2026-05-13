# Shared utilities for the gene_annotation_llm pipeline.

suppressMessages({
  library(yaml)
  library(tidyverse)
})

load_config <- function(path) {
  if (!file.exists(path)) stop("Config file not found: ", path)
  cfg <- yaml::read_yaml(path)
  # Resolve output directory relative to config file dir
  if (!is.null(cfg$study$out_dir) && !dir.exists(cfg$study$out_dir)) {
    dir.create(cfg$study$out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  cfg
}

# Standard expected fields written by the LLM agents
AGENT_FIELDS <- c(
  "gene", "protein_class", "molecular_action", "key_substrates",
  "subcellular", "tissues", "cell_types", "pathways",
  "ko_phenotype", "ko_severity", "neural_phenotype",
  "cerebellar_evidence", "cancer_types", "cancer_role",
  "neuro_disease", "differentiation_role", "one_line_summary"
)

PROTEIN_CLASSES <- c(
  "ion channel", "transporter", "GPCR", "receptor", "kinase", "phosphatase",
  "transcription factor", "enzyme", "structural protein", "adhesion molecule",
  "scaffold/adaptor", "secreted factor", "GTPase/regulator", "ubiquitin ligase",
  "protease", "motor protein", "channel regulator", "ECM protein", "other"
)

# Lenient TSV parser that handles overflow tabs from LLM outputs
parse_batch_tsv <- function(f) {
  lines <- readLines(f, warn = FALSE)
  if (length(lines) < 2) return(NULL)
  parsed <- lapply(lines, function(l) strsplit(l, "\t", fixed = TRUE)[[1]])
  data_rows <- parsed[-1]
  fixed <- lapply(data_rows, function(r) {
    if (length(r) == 17) return(r)
    if (length(r) > 17) return(c(r[1:16], paste(r[17:length(r)], collapse = " ")))
    if (length(r) < 17) return(c(r, rep(NA, 17 - length(r))))
  })
  df <- as.data.frame(do.call(rbind, fixed), stringsAsFactors = FALSE)
  colnames(df) <- AGENT_FIELDS
  df
}

# Read a gene list (CSV/TSV) with a configurable symbol column
read_gene_list <- function(cfg) {
  path <- cfg$input$gene_list
  symbol_col <- cfg$input$symbol_column
  if (!file.exists(path)) stop("Gene list not found: ", path)
  sep <- if (grepl("\\.tsv$", path, ignore.case = TRUE)) "\t" else ","
  df <- read.table(path, sep = sep, header = TRUE,
    stringsAsFactors = FALSE, quote = "\"")
  if (!symbol_col %in% colnames(df))
    stop("symbol_column '", symbol_col, "' not in file. Available: ",
      paste(colnames(df), collapse = ", "))
  # Normalize column names
  df$gene_symbol <- df[[symbol_col]]
  if (!is.null(cfg$input$ortholog_column) &&
      cfg$input$ortholog_column %in% colnames(df)) {
    df$ortholog <- df[[cfg$input$ortholog_column]]
  } else {
    df$ortholog <- NA_character_
  }
  df
}

# Helper: standard output file paths
out_path <- function(cfg, name) {
  file.path(cfg$study$out_dir, paste0(name, "_", cfg$study$name))
}
