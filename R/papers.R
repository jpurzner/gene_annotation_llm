# Choose which papers the LLM reads for a gene, and how much of each.
#
# A PubMed hit on a gene name is often not about the gene: 35-45% of abstracts
# name it once, commonly in a list of screen hits. Papers about the gene are
# shown whole. The rest are cut to the sentences naming it, and only used when
# there are few papers about it.

# Regular expression matching any of a gene's names as a whole word
name_pattern <- function(names) {
  names <- unique(names[!is_blank(names)])
  escaped <- gsub("([^A-Za-z0-9])", "\\\\\\1", names)
  paste0("(?<![A-Za-z0-9])(", paste(escaped, collapse = "|"), ")(?![A-Za-z0-9])")
}

names_gene <- function(x, pattern) grepl(pattern, x, perl = TRUE, ignore.case = TRUE)

count_names <- function(x, pattern)
  lengths(regmatches(x, gregexpr(pattern, x, perl = TRUE, ignore.case = TRUE)))

split_sentences <- function(x) strsplit(x, "(?<=[.!?])\\s+(?=[A-Z0-9])", perl = TRUE)[[1]]

# "about":   in the title, or named 3+ times in the abstract
# "mention": named once or twice
# "list":    every mention sits in a sentence listing 5+ gene-like symbols
# "unnamed": found by PubMed, but none of the gene's names are in the text
paper_focus <- function(title, abstract, pattern) {
  if (names_gene(title, pattern)) return("about")
  n <- count_names(abstract, pattern)
  if (n >= 3) return("about")
  if (n == 0) return("unnamed")
  s <- split_sentences(abstract)
  s <- s[names_gene(s, pattern)]
  symbols <- lengths(regmatches(s, gregexpr("\\b[A-Z][A-Za-z]*[0-9A-Z][A-Za-z0-9-]*\\b", s)))
  if (all(symbols >= 5)) "list" else "mention"
}

# The sentences naming the gene, plus the closing sentence for context
excerpt <- function(abstract, pattern) {
  s <- split_sentences(abstract)
  keep <- which(names_gene(s, pattern))
  if (length(keep) == 0) return(abstract)
  keep <- union(keep, length(s))
  gap <- c(keep[1] > 1, diff(keep) > 1)
  paste0(ifelse(gap, "[...] ", ""), s[keep], collapse = " ")
}

# papers: one gene's papers in search order (columns title, abstract).
# Keeps up to max_papers, papers about the gene first. Other papers only fill
# in up to min_papers. Adds `focus` and `text`, the part to show.
select_papers <- function(papers, names, max_papers = 10, min_papers = 5) {
  pattern <- name_pattern(names)
  title <- ifelse(is.na(papers$title), "", papers$title)
  papers$abstract <- gsub("\\s+", " ", papers$abstract)
  papers$focus <- mapply(paper_focus, title, papers$abstract,
    MoreArgs = list(pattern = pattern), USE.NAMES = FALSE)
  papers <- papers[order(match(papers$focus, c("about", "mention", "list", "unnamed"))), ]
  n_about <- sum(papers$focus == "about")
  papers <- head(papers, min(max_papers, max(n_about, min_papers)))
  whole <- papers$focus == "about"
  papers$text <- papers$abstract
  papers$text[!whole] <- vapply(papers$abstract[!whole], excerpt, "", pattern = pattern, USE.NAMES = FALSE)
  papers
}
