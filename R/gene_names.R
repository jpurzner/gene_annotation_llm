# Match the symbols in a gene list to current official symbols.
#
# Older gene lists carry retired names (Fam63b is now Mindy2, Odz1 is Tenm1).
# Databases and recent papers use the current one, so a retired name makes a
# well-studied gene look unknown.

# reference: data.frame with one row per official gene and columns
#   current_symbol, synonyms ("|"-separated)
# Returns one row per input symbol with the matching reference row number and
#   symbol_status: current | renamed | ambiguous | unresolved
match_symbols <- function(symbols, reference) {
  syn <- strsplit(ifelse(is.na(reference$synonyms), "", reference$synonyms), "|", fixed = TRUE)
  syn_row <- rep(seq_along(syn), lengths(syn))
  syn_name <- trimws(unlist(syn))

  row <- match(symbols, reference$current_symbol)
  status <- ifelse(is.na(row), "unresolved", "current")

  # Retired names: exact synonym first, then either kind ignoring case
  lookups <- list(
    function(s) unique(syn_row[syn_name == s]),
    function(s) which(toupper(reference$current_symbol) == toupper(s)),
    function(s) unique(syn_row[toupper(syn_name) == toupper(s)]))
  for (i in which(is.na(row))) {
    for (lookup in lookups) {
      hits <- lookup(symbols[i])
      if (length(hits) == 0) next
      if (length(hits) == 1) { row[i] <- hits; status[i] <- "renamed" }
      else status[i] <- "ambiguous"
      break
    }
  }
  data.frame(gene_symbol = symbols, reference_row = row, symbol_status = status,
    stringsAsFactors = FALSE)
}

# Coarse gene type from MGI's "Feature Type"
gene_type <- function(feature_type) {
  dplyr::case_when(
    is.na(feature_type) ~ NA_character_,
    grepl("pseudogene", feature_type) & !grepl("polymorphic", feature_type) ~ "pseudogene",
    grepl("RNA", feature_type) ~ "non-coding RNA",
    grepl("protein coding|gene segment|polymorphic", feature_type) ~ "protein coding",
    TRUE ~ "unclassified")
}

# Synonyms specific enough to search PubMed with. Short or purely alphabetic
# ones ("Hr", "ST5", "REST", "CAT") mostly match unrelated text.
searchable_synonyms <- function(synonyms) {
  s <- unique(split_list(synonyms, "\\|"))
  s[nchar(s) >= 4 & grepl("[A-Za-z]{2}", s) & grepl("[0-9]", s) & !grepl("[^A-Za-z0-9-]", s)]
}
