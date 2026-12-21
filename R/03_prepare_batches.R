# Step 3: Prepare per-batch text bundles for the LLM.
# Usage: Rscript R/03_prepare_batches.R --config path/to/config.yaml
#
# metadata_columns are deliberately NOT written into the bundles. If the LLM
# sees a gene's H3K27me3 status or expression timing, it repeats it back as
# biology, and any later test of annotation against that column is circular.

suppressPackageStartupMessages(library(optparse))
source("R/utils.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"))))
cfg <- load_config(opt$config)

info_path <- out_path(cfg, "gene_info.csv")
if (!file.exists(info_path)) stop("Run --step fetch first (missing ", info_path, ")")
info <- readr::read_csv(info_path, col_types = readr::cols(.default = "c"))
for (col in c("uniprot_protein", "uniprot_function", "uniprot_location", "uniprot_families",
    "uniprot_source", "phenotype_terms"))
  if (is.null(info[[col]])) info[[col]] <- NA_character_

papers_path <- out_path(cfg, "papers.rds")
if (isTRUE(cfg$datasets$pubmed) && !file.exists(papers_path))
  stop("Run --step pubmed first (missing ", papers_path, ")")
papers <- if (isTRUE(cfg$datasets$pubmed)) readRDS(papers_path) else
  data.frame(gene_symbol = character(), pmid = character(), title = character(),
    year = character(), abstract = character(), rank = integer())
max_papers <- as.integer(cfg$agent$max_papers_in_prompt)
max_chars <- as.integer(cfg$agent$max_chars_per_abstract)

# Shorten from the middle: the findings are usually at the end of an abstract
shorten <- function(x, limit) {
  if (nchar(x) <= limit) return(x)
  head_n <- floor(limit * 0.4)
  paste0(substr(x, 1, head_n), " [...] ", substr(x, nchar(x) - (limit - head_n) + 1, nchar(x)))
}

papers_by_gene <- papers %>%
  dplyr::filter(!is.na(abstract), nchar(abstract) > 10) %>%
  dplyr::arrange(rank) %>% dplyr::group_by(gene_symbol) %>%
  dplyr::slice_head(n = max_papers) %>% dplyr::ungroup() %>%
  { split(., .$gene_symbol) }

gene_bundle <- function(g) {
  shown <- papers_by_gene[[g$gene_symbol]]
  names <- c(if (g$current_symbol != g$gene_symbol) paste("Current symbol:", g$current_symbol),
    if (!is.na(g$ortholog)) paste("Human ortholog:", g$ortholog),
    if (!is.na(g$synonyms)) paste("Also known as:",
      paste(head(split_list(g$synonyms, "\\|"), 12), collapse = ", ")))
  uniprot <- c(Protein = g$uniprot_protein, Family = g$uniprot_families,
    Location = g$uniprot_location, Function = g$uniprot_function)
  uniprot <- uniprot[!is.na(uniprot)]
  c(paste0("========== GENE: ", g$gene_symbol, " =========="),
    if (!is.na(g$gene_name)) paste("Name:", g$gene_name),
    if (!is.na(g$gene_type)) paste("Gene type:", g$gene_type), names, "",
    if (length(uniprot) > 0) c(paste0("--- UniProt",
        if (g$uniprot_source %in% "human ortholog") " (function from the human ortholog)", " ---"),
      paste0(names(uniprot), ": ", vapply(uniprot, shorten, "", limit = 1500)), ""),
    if (!is.na(g$phenotype_terms))
      c("--- MGI Mutant Mouse Phenotypes ---", shorten(g$phenotype_terms, 800), ""),
    if (!is.null(shown)) c(paste0("--- Papers (", nrow(shown), ") ---"),
      unlist(lapply(seq_len(nrow(shown)), function(j) c(
        paste0("[PMID ", shown$pmid[j], "] ", shown$title[j], " (", shown$year[j], ")"),
        shorten(gsub("\\s+", " ", shown$abstract[j]), max_chars), "---")))), "")
}

# Genes with nothing to read are not sent: the LLM could only guess. The merge
# step labels them from the gene databases instead.
has_text <- !is.na(info$uniprot_function) | !is.na(info$uniprot_families) |
  !is.na(info$phenotype_terms) | info$gene_symbol %in% names(papers_by_gene)
cat("Genes with text for the LLM:", sum(has_text), "/", nrow(info), "\n")
sent <- info[has_text, ]
if (nrow(sent) == 0) stop("No gene has any text to annotate from")

dir <- batch_dir(cfg)
dir.create(dir, showWarnings = FALSE, recursive = TRUE)
batch <- ceiling(seq_len(nrow(sent)) / as.integer(cfg$agent$batch_size))
n_batches <- max(batch)
new_files <- lapply(seq_len(n_batches), function(b) {
  sub <- sent[batch == b, ]
  c(paste0("# Batch ", b, " / ", n_batches, " - ", nrow(sub), " genes"), "",
    unlist(lapply(seq_len(nrow(sub)), function(i) gene_bundle(sub[i, ]))))
})
names(new_files) <- sprintf("batch_%02d.txt", seq_len(n_batches))

# ---- Prompt ----
tmpl <- cfg$agent$prompt_template
if (!file.exists(tmpl)) stop("Prompt template not found: ", tmpl)
field_lines <- vapply(SCHEMA$fields, function(f) paste0("- `", f$name, "`",
  switch(f$type, list = " (list)", enum = " (one value)", ""), ": ", sub("\\.?$", ".", trimws(f$description)),
  if (f$type == "enum") paste0(" Allowed: ", paste(f$values, collapse = " / "), ".")), "")
prompt <- paste(readLines(tmpl, encoding = "UTF-8"), collapse = "\n")
for (slot in list(c("{CONTEXT}", cfg$agent$context), c("{FOCUS}", cfg$agent$focus),
                  c("{FIELDS}", paste(field_lines, collapse = "\n")))) {
  if (length(slot) < 2) stop("Config is missing agent.context or agent.focus")
  prompt <- gsub(slot[1], trimws(slot[2]), prompt, fixed = TRUE)
}
new_files[["agent_prompt.md"]] <- prompt
# Same prompt for pasting into a chat window, where the reply format is not enforced
new_files[["agent_prompt_manual.md"]] <- paste0(prompt, "\n\n## Output format\n\n",
  "Reply with ONLY a tab-separated table: this header row, then one row per gene.\n",
  "Every row needs exactly ", length(AGENT_FIELDS), " cells. Write NA in an empty cell; never skip one.\n",
  "Never put a tab or line break inside a cell. Separate list items with \"; \".\n\n",
  paste(AGENT_FIELDS, collapse = "\t"))

# ---- Write, setting aside results that no longer match their batch ----
same <- function(name) file.exists(file.path(dir, name)) && identical(
  paste(readLines(file.path(dir, name), encoding = "UTF-8"), collapse = "\n"),
  paste(enc2utf8(new_files[[name]]), collapse = "\n"))
results <- list.files(dir, pattern = "^batch_[0-9]+_results\\.tsv$")
keep <- if (same("agent_prompt.md")) Filter(function(r) {
  txt <- sub("_results\\.tsv$", ".txt", r); txt %in% names(new_files) && same(txt)
}, results) else character()
stale <- setdiff(results, keep)
if (length(stale) > 0) {
  old_dir <- file.path(dir, format(Sys.time(), "superseded_%Y%m%d_%H%M%S"))
  dir.create(old_dir)
  file.rename(file.path(dir, stale), file.path(old_dir, stale))
  cat("Moved", length(stale), "result file(s) from an earlier version of these batches to\n ",
    old_dir, "\n")
}
unlink(list.files(dir, pattern = "^batch_[0-9]+\\.txt$", full.names = TRUE))
for (name in names(new_files)) {
  con <- file(file.path(dir, name), open = "wb")
  writeLines(enc2utf8(new_files[[name]]), con, useBytes = TRUE)
  close(con)
}
write.csv(data.frame(gene_symbol = sent$gene_symbol, batch_file = sprintf("batch_%02d.txt", batch),
  results_file = sprintf("batch_%02d_results.tsv", batch),
  shown_pmids = vapply(sent$gene_symbol, function(s)
    paste(papers_by_gene[[s]]$pmid, collapse = "; "), "")),
  file.path(dir, "manifest.csv"), row.names = FALSE)

cat("Wrote", n_batches, "batches to:", dir, "\n")
cat("Next: python python/run_agents.py --config", opt$config, "\n")
