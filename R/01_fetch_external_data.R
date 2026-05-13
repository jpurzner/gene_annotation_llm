# Step 1: Fetch external annotation data (UniProt, MGI phenotypes)
# Usage: Rscript R/01_fetch_external_data.R --config path/to/config.yaml

suppressMessages({
  library(optparse)
  library(tidyverse)
})
source("R/utils.R")

opt_list <- list(make_option("--config", type = "character", help = "YAML config"))
opt <- parse_args(OptionParser(option_list = opt_list))
cfg <- load_config(opt$config)

species <- cfg$study$species
genes <- read_gene_list(cfg)
cat("Genes loaded:", nrow(genes), "(species:", species, ")\n")

# -----------------------------------------------------------------------------
# UniProt function descriptions
# -----------------------------------------------------------------------------
if (isTRUE(cfg$datasets$uniprot)) {
  cat("\nFetching UniProt function descriptions...\n")
  taxid <- if (species == "mouse") "10090" else if (species == "human") "9606"
    else stop("Species must be 'mouse' or 'human'")

  uniprot_url <- paste0(
    "https://rest.uniprot.org/uniprotkb/stream?query=organism_id:", taxid,
    "+AND+reviewed:true&fields=accession,gene_names,protein_name,cc_function&format=tsv")

  uniprot_path <- file.path(cfg$study$out_dir, paste0("uniprot_", species, ".tsv"))
  download.file(uniprot_url, uniprot_path, quiet = TRUE)

  up <- read.table(uniprot_path, sep = "\t", header = TRUE,
    stringsAsFactors = FALSE, quote = "", fill = TRUE, comment.char = "")
  up$primary_gene <- sapply(strsplit(up$Gene.Names, " "), function(x) x[1])
  up$func_clean <- gsub("\\{ECO:[^\\}]+\\}", "", up$Function..CC.)
  up$func_clean <- gsub("^FUNCTION: ", "", up$func_clean)
  up$func_clean <- gsub("\\s+", " ", trimws(up$func_clean))

  # Match to our gene list
  matched <- genes %>%
    dplyr::mutate(sym_upper = toupper(gene_symbol)) %>%
    dplyr::left_join(
      up %>% dplyr::select(primary_gene, Protein.names, func_clean) %>%
        dplyr::mutate(sym_upper = toupper(primary_gene)) %>%
        dplyr::filter(!duplicated(sym_upper)),
      by = "sym_upper") %>%
    dplyr::select(gene_symbol, ortholog, uniprot_protein = Protein.names,
      uniprot_function = func_clean)

  write.csv(matched, out_path(cfg, "uniprot_functions.csv"), row.names = FALSE)
  cat("  UniProt mapped:", sum(!is.na(matched$uniprot_function)), "/", nrow(matched), "\n")
}

# -----------------------------------------------------------------------------
# MGI mouse knockout phenotypes (mouse-only)
# -----------------------------------------------------------------------------
if (isTRUE(cfg$datasets$mgi_phenotypes) && species == "mouse") {
  cat("\nFetching MGI phenotype data...\n")
  for (f in c("MGI_GenePheno.rpt", "VOC_MammalianPhenotype.rpt", "MRK_List2.rpt")) {
    url <- paste0("https://www.informatics.jax.org/downloads/reports/", f)
    path <- file.path(cfg$study$out_dir, f)
    if (!file.exists(path)) download.file(url, path, quiet = TRUE)
  }

  mp_ont <- read.table(file.path(cfg$study$out_dir, "VOC_MammalianPhenotype.rpt"),
    sep = "\t", header = FALSE, stringsAsFactors = FALSE, quote = "", fill = TRUE,
    col.names = c("mp_id", "mp_name", "mp_description"))

  pheno_raw <- read.table(file.path(cfg$study$out_dir, "MGI_GenePheno.rpt"),
    sep = "\t", header = FALSE, stringsAsFactors = FALSE, quote = "", fill = TRUE,
    col.names = c("allelic_comp", "allele", "allele_mgi", "strain", "mp_id",
      "pmid", "gene_mgi", "genotype_mgi"))

  mrk <- read.table(file.path(cfg$study$out_dir, "MRK_List2.rpt"),
    sep = "\t", header = TRUE, stringsAsFactors = FALSE, quote = "",
    fill = TRUE, comment.char = "")
  mrk_map <- mrk %>%
    dplyr::select(gene_mgi = MGI.Accession.ID, mgi_symbol = Marker.Symbol) %>%
    dplyr::filter(!duplicated(gene_mgi))

  pheno_genes <- pheno_raw %>%
    dplyr::inner_join(mrk_map, by = "gene_mgi") %>%
    dplyr::inner_join(mp_ont %>% dplyr::select(mp_id, mp_name), by = "mp_id")

  pheno_summary <- pheno_genes %>%
    dplyr::filter(mgi_symbol %in% genes$gene_symbol) %>%
    dplyr::group_by(mgi_symbol) %>%
    dplyr::summarise(
      n_phenotypes = n_distinct(mp_name),
      n_publications = n_distinct(pmid),
      phenotype_terms = paste(unique(mp_name), collapse = " | "),
      .groups = "drop")

  write.csv(pheno_summary, out_path(cfg, "mgi_phenotypes.csv"), row.names = FALSE)
  cat("  MGI phenotypes mapped:", nrow(pheno_summary), "/", nrow(genes), "\n")
}

cat("\n=== Step 1 done ===\n")
