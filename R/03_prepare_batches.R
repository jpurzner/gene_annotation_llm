# Step 3: Prepare per-batch text bundles for the LLM agents.
# Usage: Rscript R/03_prepare_batches.R --config path/to/config.yaml

suppressMessages({
  library(optparse)
  library(tidyverse)
})
source("R/utils.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"))))
cfg <- load_config(opt$config)

genes <- read_gene_list(cfg)
n_per <- as.integer(cfg$agent$batch_size)
genes$batch <- ceiling(seq_len(nrow(genes)) / n_per)
n_batches <- max(genes$batch)

batch_dir <- file.path(cfg$study$out_dir, paste0("batches_", cfg$study$name))
dir.create(batch_dir, showWarnings = FALSE, recursive = TRUE)

# Load optional data sources
uniprot_path <- out_path(cfg, "uniprot_functions.csv")
mgi_path <- out_path(cfg, "mgi_phenotypes.csv")
compiled_path <- out_path(cfg, "compiled_text.rds")

uniprot <- if (file.exists(uniprot_path)) read.csv(uniprot_path, stringsAsFactors = FALSE) else NULL
mgi <- if (file.exists(mgi_path)) read.csv(mgi_path, stringsAsFactors = FALSE) else NULL
compiled <- if (file.exists(compiled_path)) readRDS(compiled_path) else NULL

# Read the prompt template
prompt_file <- cfg$agent$prompt_template
prompt_tmpl <- if (file.exists(prompt_file)) paste(readLines(prompt_file), collapse = "\n") else ""

truncate_abstracts <- function(txt, max_papers = 10, max_chars = 500) {
  if (is.na(txt) || nchar(txt) < 10) return("")
  papers <- strsplit(txt, " \\|\\|\\| ")[[1]] %>% head(max_papers)
  papers <- sapply(papers, function(p)
    if (nchar(p) > max_chars) paste0(substr(p, 1, max_chars - 3), "...") else p)
  paste(papers, collapse = "\n---\n")
}

# Pass-through metadata columns
meta_cols <- cfg$input$metadata_columns

for (b in 1:n_batches) {
  sub <- genes %>% dplyr::filter(batch == b)
  lines <- c(paste0("# Batch ", b, " / ", n_batches, " — ",
                     nrow(sub), " genes — study: ", cfg$study$name), "")

  for (i in seq_len(nrow(sub))) {
    g <- sub[i, ]; sym <- g$gene_symbol
    lines <- c(lines, paste0("========== GENE: ", sym, " =========="))

    # Pass-through metadata (e.g. timing, K27me3 status)
    if (length(meta_cols) > 0) {
      meta_str <- paste(sapply(meta_cols, function(m)
        if (m %in% colnames(g)) paste0(m, ": ", g[[m]]) else NULL),
        collapse = " | ")
      if (nzchar(meta_str)) lines <- c(lines, meta_str)
    }
    if (!is.na(g$ortholog) && g$ortholog != "")
      lines <- c(lines, paste0("Human ortholog: ", g$ortholog))
    lines <- c(lines, "")

    # UniProt
    if (!is.null(uniprot)) {
      up_row <- uniprot %>% dplyr::filter(gene_symbol == sym)
      if (nrow(up_row) > 0 && !is.na(up_row$uniprot_function[1]) &&
          nchar(up_row$uniprot_function[1]) > 10) {
        lines <- c(lines, "--- UniProt Function ---",
          substr(up_row$uniprot_function[1], 1, 1500), "")
      }
    }

    # MGI phenotype
    if (!is.null(mgi)) {
      m_row <- mgi %>% dplyr::filter(mgi_symbol == sym)
      if (nrow(m_row) > 0 && !is.na(m_row$phenotype_terms[1])) {
        pt <- m_row$phenotype_terms[1]
        if (nchar(pt) > 800) pt <- paste0(substr(pt, 1, 797), "...")
        lines <- c(lines, "--- MGI Knockout Phenotypes ---", pt, "")
      }
    }

    # Abstracts
    if (!is.null(compiled)) {
      c_row <- compiled %>% dplyr::filter(symbol == sym)
      if (nrow(c_row) > 0 && !is.na(c_row$combined_text[1])) {
        lines <- c(lines, paste0("--- Abstracts (", c_row$n_papers[1], " papers) ---"),
          truncate_abstracts(c_row$combined_text[1]), "")
      }
    }

    lines <- c(lines, "")
  }

  fname <- file.path(batch_dir, sprintf("batch_%02d.txt", b))
  writeLines(lines, fname)
}

# Write a manifest including the prompt that should be sent with each batch
manifest <- data.frame(
  batch_number = 1:n_batches,
  batch_file = sprintf("batch_%02d.txt", 1:n_batches),
  results_file = sprintf("batch_%02d_results.tsv", 1:n_batches),
  stringsAsFactors = FALSE)
write.csv(manifest, file.path(batch_dir, "manifest.csv"), row.names = FALSE)

# Write the final prompt that the user / orchestrator should send to the LLM
final_prompt <- gsub("\\{CONTEXT\\}", cfg$agent$context, prompt_tmpl, fixed = FALSE)
final_prompt <- gsub("\\{FOCUS\\}", cfg$agent$focus, final_prompt, fixed = FALSE)
writeLines(final_prompt, file.path(batch_dir, "agent_prompt.md"))

cat("Wrote", n_batches, "batches to:", batch_dir, "\n")
cat("Next: feed each batch_NN.txt + agent_prompt.md to your LLM, saving result\n")
cat("      as batch_NN_results.tsv in the same directory.\n")
cat("      See python/run_agents.py for an automated Claude API runner.\n")
