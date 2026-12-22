# Step 2: Tiered PubMed abstract retrieval
# Usage: Rscript R/02_fetch_pubmed.R --config path/to/config.yaml
#
# Set ENTREZ_KEY to a free NCBI API key to search about three times faster.
# Searches are cached per gene, so an interrupted run carries on where it
# stopped. A gene is searched again if its names or your tiers change.

suppressPackageStartupMessages({
  library(optparse)
  library(rentrez)
  library(xml2)
})
source("R/utils.R")
source("R/gene_names.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"))))
cfg <- load_config(opt$config)

if (!isTRUE(cfg$datasets$pubmed)) {
  cat("PubMed disabled in config. Skipping.\n"); quit(save = "no")
}
info_path <- out_path(cfg, "gene_info.csv")
if (!file.exists(info_path)) stop("Run --step fetch first (missing ", info_path, ")")
info <- readr::read_csv(info_path, col_types = readr::cols(.default = "c"))
tiers <- cfg$pubmed$tiers
if (length(tiers) == 0) stop("Config has no pubmed.tiers")
max_papers <- as.integer(cfg$pubmed$max_papers_per_gene)
min_papers <- as.integer(cfg$pubmed$min_papers_before_synonyms)

with_retries <- function(f, tries = 4) {
  for (i in seq_len(tries)) {
    result <- tryCatch(f(), error = identity)
    if (!inherits(result, "error")) return(result)
    if (i < tries) Sys.sleep(2^i)
  }
  stop(conditionMessage(result))
}

search_tiers <- function(names, collected = NULL) {
  gene_part <- paste0("(", paste0('"', names, '"[Title/Abstract]', collapse = " OR "), ")")
  for (tier in tiers) {
    remaining <- max_papers - NROW(collected)
    if (remaining <= 0) break
    terms <- unlist(tier$terms)
    terms <- terms[!is_blank(terms)]
    query <- if (length(terms) == 0) gene_part else
      paste0(gene_part, " AND (", paste(terms, collapse = " OR "), ")")
    # rentrez pauses between requests to respect NCBI's rate limit
    ids <- with_retries(function() entrez_search(db = "pubmed", term = query,
      retmax = max_papers + 5, sort = "relevance")$ids)
    new <- head(setdiff(unlist(ids), collected$pmid), remaining)
    if (length(new) > 0)
      collected <- rbind(collected, data.frame(pmid = new, tier = tier$name, stringsAsFactors = FALSE))
  }
  collected
}

# ---- Search ----
cache_path <- out_path(cfg, "pubmed_searches.rds")
cache <- if (file.exists(cache_path)) readRDS(cache_path) else list()
cat("Tiered PubMed search:", nrow(info), "genes,", length(tiers), "tiers, up to",
  max_papers, "papers/gene\n")

failed <- character()
for (i in seq_len(nrow(info))) {
  g <- info[i, ]
  names <- c(g$gene_symbol, g$current_symbol, g$ortholog)
  names <- names[!is_blank(names) & !duplicated(toupper(names))]
  synonyms <- setdiff(searchable_synonyms(g$synonyms), names)
  key <- rlang::hash(list(names, synonyms, tiers, max_papers, min_papers))
  if (identical(cache[[g$gene_symbol]]$key, key)) next
  if (i %% 50 == 0 || i == 1)
    cat(sprintf("[%s] %d / %d: %s\n", format(Sys.time(), "%H:%M:%S"), i, nrow(info), g$gene_symbol))
  tryCatch({
    papers <- search_tiers(names)
    if (NROW(papers) < min_papers && length(synonyms) > 0)
      papers <- search_tiers(head(synonyms, 8), papers)
    cache[[g$gene_symbol]] <- list(key = key, papers = papers)
  }, error = function(e) {
    cat("  search failed for", g$gene_symbol, "-", conditionMessage(e), "\n")
    failed <<- c(failed, g$gene_symbol)
  })
  if (i %% 25 == 0) saveRDS(cache, cache_path)
}
saveRDS(cache, cache_path)
if (length(failed) > 0)
  stop(length(failed), " gene(s) could not be searched: ", paste(head(failed, 20), collapse = ", "),
    ". Re-run this step to retry only those.")

assigned <- dplyr::bind_rows(lapply(setNames(nm = info$gene_symbol),
  function(s) cache[[s]]$papers), .id = "gene_symbol")
if (nrow(assigned) == 0) stop("PubMed returned no papers for any gene")
assigned <- assigned %>% dplyr::group_by(gene_symbol) %>%
  dplyr::mutate(rank = dplyr::row_number()) %>% dplyr::ungroup()

# ---- Fetch records ----
abs_path <- out_path(cfg, "pubmed_records.rds")
records <- if (file.exists(abs_path)) readRDS(abs_path) else
  data.frame(pmid = character(), title = character(), year = character(), abstract = character())
needed <- setdiff(unique(assigned$pmid), records$pmid)
cat("\nUnique papers:", length(unique(assigned$pmid)), " still to fetch:", length(needed), "\n")

text_of <- function(node, xpath) paste(xml_text(xml_find_all(node, xpath)), collapse = " ")
for (ids in split(needed, ceiling(seq_along(needed) / 200))) {
  doc <- with_retries(function()
    read_xml(entrez_fetch(db = "pubmed", id = ids, rettype = "xml")))
  records <- rbind(records, dplyr::bind_rows(lapply(xml_find_all(doc, "//PubmedArticle"), function(a)
    data.frame(pmid = text_of(a, "./MedlineCitation/PMID"),
      title = text_of(a, "./MedlineCitation/Article/ArticleTitle"),
      year = substr(text_of(a, "./MedlineCitation/Article/Journal/JournalIssue/PubDate/*[self::Year or self::MedlineDate]"), 1, 4),
      abstract = text_of(a, "./MedlineCitation/Article/Abstract/AbstractText")))))
  saveRDS(records, abs_path)
}

papers <- assigned %>% dplyr::left_join(records, by = "pmid")
saveRDS(papers, out_path(cfg, "papers.rds"))
n_per_gene <- table(factor(papers$gene_symbol, info$gene_symbol))
cat("Papers per gene: median", median(n_per_gene), "  genes with none:", sum(n_per_gene == 0), "\n")
cat("\n=== Step 2 done ===\n")
