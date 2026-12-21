# Step 1: Resolve gene names and fetch annotation data (MGI, UniProt)
# Usage: Rscript R/01_fetch_external_data.R --config path/to/config.yaml
#
# Writes gene_info_<study>.csv: one row per input gene with its current symbol,
# gene type, synonyms, ortholog, UniProt annotation and knockout phenotypes.

suppressPackageStartupMessages(library(optparse))
source("R/utils.R")
source("R/gene_names.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", help = "YAML config"))))
cfg <- load_config(opt$config)
species <- cfg$study$species
genes <- read_gene_list(cfg)
cat("Genes loaded:", nrow(genes), "(species:", species, ")\n")

# Download once. The file only gets its final name when complete, so an
# interrupted download is never mistaken for a cached one.
options(timeout = max(900, getOption("timeout")))
cached_download <- function(url, name) {
  path <- file.path(cfg$study$out_dir, name)
  if (!file.exists(path)) {
    cat("  downloading", name, "...\n")
    part <- paste0(path, ".part")
    on.exit(unlink(part))
    if (download.file(url, part, quiet = TRUE, mode = "wb") != 0) stop("Download failed: ", url)
    if (!file.rename(part, path)) stop("Could not write ", path)
  }
  path
}
fetch_mgi <- function(f)
  cached_download(paste0("https://www.informatics.jax.org/downloads/reports/", f), f)

fetch_uniprot <- function(sp) {
  taxid <- c(mouse = "10090", human = "9606")[[sp]]
  fields <- "accession,gene_primary,gene_synonym,protein_name,cc_function,cc_subcellular_location,protein_families,keyword"
  path <- cached_download(paste0(
    "https://rest.uniprot.org/uniprotkb/stream?query=organism_id:", taxid,
    "+AND+reviewed:true&fields=", fields, "&format=tsv"), paste0("uniprot_", sp, "_v2.tsv"))
  up <- read_tsv_chr(path)
  names(up) <- c("accession", "symbol", "synonyms", "protein", "func", "location", "families", "keywords")
  clean <- function(x, label) {
    x <- gsub("\\s*\\{ECO:[^}]+\\}", "", x)
    trimws(gsub("\\s+", " ", sub(paste0("^", label, ": "), "", x)))
  }
  up %>%
    dplyr::mutate(func = clean(func, "FUNCTION"),
      location = sub(" Note=.*$", "", clean(location, "SUBCELLULAR LOCATION")),
      symbol = sub(";.*$", "", symbol)) %>%
    dplyr::filter(!is.na(symbol)) %>%
    # Several entries can share a symbol; keep one that describes a function
    dplyr::arrange(is.na(func)) %>%
    dplyr::distinct(symbol, .keep_all = TRUE)
}

use_uniprot <- isTRUE(cfg$datasets$uniprot)
use_mgi <- species == "mouse"
up <- if (use_uniprot || !use_mgi) fetch_uniprot(species)

# ---- Current symbol, gene type, ortholog ----
cat("\nResolving gene symbols...\n")
if (use_mgi) {
  reference <- read_tsv_chr(fetch_mgi("MRK_List2.rpt")) %>%
    dplyr::filter(Marker.Type %in% c("Gene", "Pseudogene")) %>%
    dplyr::transmute(mgi_id = MGI.Accession.ID, current_symbol = Marker.Symbol,
      gene_name = Marker.Name, gene_type = gene_type(Feature.Type),
      synonyms = Marker.Synonyms..pipe.separated.)
} else {
  reference <- up %>% dplyr::transmute(mgi_id = NA_character_, current_symbol = symbol,
    gene_name = protein, gene_type = "protein coding", synonyms = gsub("[; ]+", "|", synonyms))
}
matched <- match_symbols(genes$gene_symbol, reference)
info <- cbind(matched[, c("gene_symbol", "symbol_status")], reference[matched$reference_row, ])
rownames(info) <- NULL
info$current_symbol <- dplyr::coalesce(info$current_symbol, info$gene_symbol)
info$ortholog <- genes$ortholog

status <- table(factor(info$symbol_status, c("current", "renamed", "ambiguous", "unresolved")))
cat("  ", paste(names(status), status, sep = ": ", collapse = "   "), "\n")
if (status[["renamed"]] > 0) {
  r <- info[info$symbol_status == "renamed", ]
  cat("  renamed, e.g.", paste(head(paste0(r$gene_symbol, " -> ", r$current_symbol), 8),
    collapse = ", "), "\n")
}

if (use_mgi && anyNA(info$ortholog)) {
  hom <- read_tsv_chr(fetch_mgi("HOM_MouseHumanSequence.rpt"))
  human <- hom %>% dplyr::filter(NCBI.Taxon.ID == "9606") %>%
    dplyr::distinct(DB.Class.Key, .keep_all = TRUE)
  mouse <- hom %>% dplyr::filter(NCBI.Taxon.ID == "10090")
  found <- human$Symbol[match(mouse$DB.Class.Key[match(info$mgi_id, mouse$Mouse.MGI.ID)],
    human$DB.Class.Key)]
  found[is.na(info$mgi_id)] <- NA
  cat("  human orthologs added from MGI:", sum(is.na(info$ortholog) & !is.na(found)), "\n")
  info$ortholog <- dplyr::coalesce(info$ortholog, found)
}

# ---- UniProt ----
if (use_uniprot) {
  cat("\nMatching UniProt entries...\n")
  own <- up[match(toupper(info$current_symbol), toupper(up$symbol)), ]
  info$uniprot_protein <- own$protein
  info$uniprot_function <- own$func
  info$uniprot_location <- own$location
  info$uniprot_families <- own$families
  info$uniprot_keywords <- own$keywords
  info$uniprot_source <- ifelse(is.na(own$accession), NA, species)

  if (species == "mouse") {
    # Human entries are often better curated: fill gaps from the ortholog
    hu <- fetch_uniprot("human")
    hu_ref <- hu %>% dplyr::transmute(current_symbol = symbol, synonyms = gsub("[; ]+", "|", synonyms))
    has <- !is.na(info$ortholog)
    hit <- rep(NA_integer_, nrow(info))
    hit[has] <- match_symbols(info$ortholog[has], hu_ref)$reference_row
    from_human <- is.na(info$uniprot_function) & !is.na(hu$func[hit])
    info$uniprot_source[from_human] <- "human ortholog"
    for (col in c("protein", "function", "location", "families", "keywords")) {
      name <- paste0("uniprot_", col)
      info[[name]] <- dplyr::coalesce(info[[name]], hu[[if (col == "function") "func" else col]][hit])
    }
  }
  cat("  function text:", sum(!is.na(info$uniprot_function)), "/", nrow(info),
    " (", sum(info$uniprot_source %in% "human ortholog"), " from the human ortholog)\n", sep = "")
}

# ---- MGI knockout phenotypes (mouse only) ----
if (isTRUE(cfg$datasets$mgi_phenotypes) && use_mgi) {
  cat("\nMatching MGI phenotypes...\n")
  mp <- readr::read_tsv(fetch_mgi("VOC_MammalianPhenotype.rpt"), quote = "",
    col_names = c("mp_id", "mp_name", "mp_description"), col_types = "ccc", progress = FALSE)
  pheno <- readr::read_tsv(fetch_mgi("MGI_GenePheno.rpt"), quote = "",
      col_names = c("allelic_comp", "allele", "allele_mgi", "strain", "mp_id", "pmid",
        "mgi_id", "genotype_mgi"), col_types = "cccccccc", progress = FALSE) %>%
    # Joined on MGI ID, so renamed genes still match
    dplyr::inner_join(info %>% dplyr::filter(!is.na(mgi_id)) %>%
      dplyr::select(gene_symbol, mgi_id), by = "mgi_id", relationship = "many-to-many") %>%
    dplyr::inner_join(mp %>% dplyr::select(mp_id, mp_name), by = "mp_id") %>%
    dplyr::group_by(gene_symbol) %>%
    dplyr::summarise(n_phenotypes = dplyr::n_distinct(mp_name),
      phenotype_terms = paste(unique(mp_name), collapse = " | "), .groups = "drop")
  info <- info %>% dplyr::left_join(pheno, by = "gene_symbol")
  cat("  phenotypes:", nrow(pheno), "/", nrow(info), "\n")
}

write.csv(info, out_path(cfg, "gene_info.csv"), row.names = FALSE, na = "")
cat("\nSaved:", out_path(cfg, "gene_info.csv"), "\n=== Step 1 done ===\n")
