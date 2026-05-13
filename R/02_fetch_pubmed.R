# Step 2: Tiered PubMed abstract retrieval
# Usage: Rscript R/02_fetch_pubmed.R --config path/to/config.yaml

suppressMessages({
  library(optparse)
  library(tidyverse)
  library(rentrez)
  library(xml2)
})
source("R/utils.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"))))
cfg <- load_config(opt$config)

if (!isTRUE(cfg$datasets$pubmed)) {
  cat("PubMed disabled in config. Skipping.\n"); quit(save = "no")
}

# Optional NCBI email
if (!is.null(cfg$pubmed$email) && nzchar(cfg$pubmed$email)) {
  Sys.setenv(ENTREZ_KEY = "")
  options(entrez_email = cfg$pubmed$email)
}

genes <- read_gene_list(cfg)
symbols <- genes$gene_symbol
orthologs <- setNames(genes$ortholog, genes$gene_symbol)
tiers <- cfg$pubmed$tiers
MAX_PAPERS <- as.integer(cfg$pubmed$max_papers_per_gene)

cat("Tiered PubMed search:", length(symbols), "genes,",
    length(tiers), "tiers,", MAX_PAPERS, "papers/gene\n")
cat("Estimated time: ~", round(length(symbols) * 0.4 * length(tiers) / 60, 1),
    "minutes\n\n")

all_pmids <- list(); all_needed <- character()

for (gi in seq_along(symbols)) {
  sym <- symbols[gi]; hsym <- orthologs[sym]
  if (gi %% 50 == 0 || gi == 1)
    cat(sprintf("[%s] %d / %d: %s\n", format(Sys.time(), "%H:%M:%S"),
      gi, length(symbols), sym))

  collected <- character(); tier_assign <- character()
  for (ti in seq_along(tiers)) {
    tier <- tiers[[ti]]
    remaining <- MAX_PAPERS - length(collected)
    if (remaining <= 0) break

    gene_part <- paste0("(", sym, "[Title/Abstract]")
    if (!is.na(hsym) && hsym != "" && hsym != sym)
      gene_part <- paste0(gene_part, " OR ", hsym, "[Title/Abstract])")
    else gene_part <- paste0(gene_part, ")")

    terms <- tier$terms
    if (length(terms) > 0 && nzchar(terms[[1]])) {
      query <- paste(gene_part, "AND",
        paste0("(", paste(terms, collapse = " OR "), ")"))
    } else {
      query <- gene_part
    }

    pmids <- tryCatch({
      entrez_search(db = "pubmed", term = query,
        retmax = remaining + 5, sort = "relevance")$ids
    }, error = function(e) character())

    new <- setdiff(pmids, collected) %>% head(remaining)
    if (length(new) > 0) {
      collected <- c(collected, new)
      tier_assign <- c(tier_assign, rep(tier$name, length(new)))
    }
    Sys.sleep(0.35)
  }

  all_pmids[[sym]] <- data.frame(pmid = collected, tier = tier_assign,
    rank = seq_along(collected), stringsAsFactors = FALSE)
  all_needed <- unique(c(all_needed, collected))
}

cat("\nUnique PMIDs to fetch:", length(all_needed), "\n")
saveRDS(all_pmids, out_path(cfg, "pmid_assignments.rds"))

# Batch fetch abstracts
all_abs <- list()
batch_size <- 200
n_batches <- ceiling(length(all_needed) / batch_size)
cat("Fetching abstracts in", n_batches, "batches...\n")

for (b in 1:n_batches) {
  s <- (b - 1) * batch_size + 1; e <- min(b * batch_size, length(all_needed))
  ids <- all_needed[s:e]
  if (b %% 10 == 0 || b == 1) cat("  batch", b, "/", n_batches, "\n")
  tryCatch({
    xml_doc <- xml2::read_xml(entrez_fetch(db = "pubmed", id = ids, rettype = "xml"))
    for (art in xml2::xml_find_all(xml_doc, "//PubmedArticle")) {
      pmid <- xml2::xml_text(xml2::xml_find_first(art, ".//PMID"))
      title <- xml2::xml_text(xml2::xml_find_first(art, ".//ArticleTitle"))
      abstract <- paste(
        xml2::xml_text(xml2::xml_find_all(art, ".//AbstractText")), collapse = " ")
      year <- tryCatch(
        xml2::xml_text(xml2::xml_find_first(art, ".//PubDate/Year")),
        error = function(e) NA)
      all_abs[[pmid]] <- list(title = title, abstract = abstract, year = year)
    }
  }, error = function(e) cat("  ERROR batch", b, "\n"))
  Sys.sleep(0.35)
}

cat("Fetched:", length(all_abs), "abstracts\n")
saveRDS(all_abs, out_path(cfg, "abstracts_raw.rds"))

# Compile per gene
tier_names <- sapply(tiers, "[[", "name")
compiled <- list()
for (sym in symbols) {
  pdf <- all_pmids[[sym]]
  if (is.null(pdf) || nrow(pdf) == 0) {
    compiled[[sym]] <- data.frame(symbol = sym, n_papers = 0,
      combined_text = NA_character_, titles = NA_character_,
      stringsAsFactors = FALSE); next
  }
  texts <- character(); titles <- character()
  for (j in 1:nrow(pdf)) {
    p <- pdf$pmid[j]
    if (p %in% names(all_abs)) {
      art <- all_abs[[p]]
      if (!is.null(art$abstract) && nchar(art$abstract) > 10) {
        texts <- c(texts, art$abstract); titles <- c(titles, art$title)
      }
    }
  }
  compiled[[sym]] <- data.frame(symbol = sym, n_papers = length(texts),
    combined_text = paste(texts, collapse = " ||| "),
    titles = paste(titles, collapse = " ||| "),
    stringsAsFactors = FALSE)
}
saveRDS(do.call(rbind, compiled), out_path(cfg, "compiled_text.rds"))

cat("\n=== Step 2 done ===\n")
