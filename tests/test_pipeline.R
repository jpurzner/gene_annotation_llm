# Run from the repository root: Rscript tests/test_pipeline.R
library(testthat)
source("R/utils.R"); source("R/gene_names.R"); source("R/features.R")
source("R/papers.R")

row <- function(gene, n = length(AGENT_FIELDS)) paste(c(gene, rep("x", n - 1)), collapse = "\t")
results <- function(...) { f <- tempfile(); writeLines(c(...), f); f }
header <- paste(AGENT_FIELDS, collapse = "\t")

test_that("output names keep their extension", {
  cfg <- list(study = list(out_dir = "o", name = "s"))
  expect_equal(out_path(cfg, "annotations.xlsx"), "o/annotations_s.xlsx")
})

test_that("results are read with or without text before the header", {
  expect_equal(parse_batch_tsv(results(header, row("A"), row("B")))$rows$gene, c("A", "B"))
  expect_equal(parse_batch_tsv(results("Here you go:", "```", header, row("A"), "```"))$rows$gene, "A")
  expect_error(parse_batch_tsv(results(row("A"))), "No header row")
})

test_that("rows with the wrong number of cells are rejected, not padded", {
  r <- parse_batch_tsv(results(header, row("Good"), row("Short", length(AGENT_FIELDS) - 1),
    row("Long", length(AGENT_FIELDS) + 1)))
  expect_equal(r$rows$gene, "Good")
  expect_equal(r$rejected, c("Short", "Long"))
})

test_that("an empty last cell does not count as a missing one", {
  expect_equal(nrow(parse_batch_tsv(results(header, sub("x$", "", row("A"))))$rows), 1)
})

test_that("results from before evidence columns existed still load", {
  old <- setdiff(AGENT_FIELDS, OPTIONAL_FIELDS)
  r <- parse_batch_tsv(results(paste(old, collapse = "\t"), row("A", length(old))))
  expect_equal(r$rows$evidence_pmids, NA_character_)
})

test_that("batch files split into the text of each gene", {
  b <- read_bundles(results("# Batch 1", "", "========== GENE: H2-Q5 ==========", "a", "---",
    "========== GENE: Pax6 ==========", "b"))
  expect_equal(names(b), c("H2-Q5", "Pax6"))
  expect_equal(b[["Pax6"]], c("========== GENE: Pax6 ==========", "b"))
})

test_that("gene lists drop blank and repeated symbols", {
  f <- tempfile(fileext = ".csv")
  writeLines(c("sym,note", "Atoh1,a#b", ",x", "Atoh1,y", "Pax6,z"), f)
  g <- suppressMessages(read_gene_list(list(input = list(gene_list = f, symbol_column = "sym"))))
  expect_equal(g$gene_symbol, c("Atoh1", "Pax6"))
  expect_equal(g$note[1], "a#b")
})

test_that("retired symbols resolve, and ambiguous ones are left alone", {
  ref <- data.frame(current_symbol = c("Mindy2", "Tenm1", "GeneX", "GeneY"),
    synonyms = c("Fam63b|X1", "Odz1", "Shared1", "Shared1"))
  m <- match_symbols(c("Mindy2", "Fam63b", "odz1", "Shared1", "Nope"), ref)
  expect_equal(m$symbol_status, c("current", "renamed", "renamed", "ambiguous", "unresolved"))
  expect_equal(m$reference_row, c(1, 1, 2, NA, NA))
})

test_that("only specific synonyms are used as search terms", {
  expect_equal(searchable_synonyms("Hr|REST|ST5|Kiaa0442|Arl6ip2|a gene 12"), c("Kiaa0442", "Arl6ip2"))
})

genes <- function(...) {
  d <- data.frame(..., stringsAsFactors = FALSE)
  for (col in c("subcellular", "tissues", "cell_types", "pathways", "evidence_basis"))
    if (is.null(d[[col]])) d[[col]] <- NA_character_
  d$gene_symbol <- paste0("g", seq_len(nrow(d))); d
}

test_that("location terms match whole meanings", {
  f <- build_features(genes(protein_class = "enzyme",
    subcellular = c("inner mitochondrial membrane", "centromere", "endoplasmic reticulum", "ER")))
  expect_equal(unname(f[, "Loc:ER"]), c(0, 0, 1, 1))
})

test_that("having no known class is never a shared feature", {
  f <- build_features(genes(protein_class = UNINFORMATIVE_CLASSES))
  expect_equal(sum(f), 0)
})

test_that("genes without enough information are kept out of the clustering", {
  a <- genes(protein_class = c("kinase", "uncharacterized", "pseudogene", "other", "other", "kinase"),
    subcellular = c("nucleus", "nucleus", NA, NA, "Golgi", "nucleus"),
    tissues = c("brain", "brain", NA, "brain, liver, lung, heart", "brain, liver", "brain"),
    evidence_basis = c("direct", "direct", "none", "direct", "direct", "none"))
  expect_equal(exclusion_reason(a, build_features(a)), c(NA, "function unknown", "pseudogene",
    "too little information", NA, "no usable evidence"))
})

test_that("UniProt keywords suggest a class", {
  expect_equal(class_from_keywords(c("Nucleus;RNA-binding", "Ribosomal protein;RNA-binding", "Membrane", NA)),
    c("RNA-binding/processing", "ribosome/translation", NA, NA))
  expect_true(all(names(KEYWORD_CLASSES) %in% PROTEIN_CLASSES))
})

test_that("papers about the gene come first and passing mentions are cut down", {
  p <- data.frame(pmid = as.character(1:5), stringsAsFactors = FALSE,
    title = c("A screen", "A cohort", "Mindy2 trims ubiquitin", "Cell atlas", "Unrelated"),
    abstract = c(
      "We screened cells. Hits were CAST, FAM63B, GABPA, HDAC1, HSF1 and ISM2. More work is needed.",
      "Background here. FAM63B loss slowed growth. Other data followed. We conclude it matters.",
      "Ubiquitin is a signal. It is trimmed.",
      "FAM63B was studied. FAM63B was high. FAM63B was needed.",
      "Nothing about it."))
  names <- c("Fam63b", "Mindy2", NA, "")
  s <- select_papers(p, names, max_papers = 10, min_papers = 5)
  expect_equal(s$pmid, c("3", "4", "2", "1", "5"))
  expect_equal(s$focus, c("about", "about", "mention", "list", "unnamed"))
  expect_equal(s$text[3], "[...] FAM63B loss slowed growth. [...] We conclude it matters.")
  expect_equal(s$text[1], p$abstract[3])
  expect_equal(select_papers(p, names, max_papers = 10, min_papers = 2)$pmid, c("3", "4"))
  expect_equal(select_papers(p, names, max_papers = 1, min_papers = 1)$pmid, "3")
})

test_that("gene names match as whole words only", {
  pat <- name_pattern(c("Hr", "H2-Q5"))
  expect_equal(names_gene(c("the HR gene", "three", "H2-Q5,", "H2-Q57"), pat), c(TRUE, FALSE, TRUE, FALSE))
})
