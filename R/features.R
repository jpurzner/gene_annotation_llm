# Turn annotations into a gene x feature matrix, and decide which genes carry
# enough information to be clustered.

# Label = regular expression, matched ignoring case
LOCATION_TERMS <- c(
  "plasma membrane" = "plasma membrane|cell membrane|cell surface",
  "synapse" = "synap", "nucleus" = "\\bnucle(us|ar|i|olus|olar|oplasm)\\b",
  "cytoplasm" = "cytoplasm|cytosol", "mitochondria" = "mitochondri",
  "ER" = "\\bER\\b|(endo|sarco)plasmic reticulum", "Golgi" = "golgi",
  "endosome/lysosome" = "endosom|lysosom", "cytoskeleton" = "cytoskelet|microtubul|actin filament|spindle",
  "centrosome/cilium" = "centrosom|centriol|cilium|cilia", "axon" = "\\baxon",
  "dendrite" = "dendrit", "growth cone" = "growth cone",
  "extracellular" = "extracellular|secreted")
TISSUE_TERMS <- c(
  "brain" = "brain|cns\\b|nervous system", "cerebellum" = "cerebell", "cortex" = "cortex|cortical",
  "hippocampus" = "hippocamp", "spinal cord" = "spinal cord", "retina" = "retina",
  "heart" = "heart|cardiac", "muscle" = "muscle", "kidney" = "kidney|renal",
  "liver" = "liver|hepat", "lung" = "\\blung|pulmonary", "bone" = "\\bbones?\\b|skelet(on|al tissue)",
  "pancreas" = "pancrea", "intestine" = "intestin|colon\\b|\\bgut\\b", "testis" = "test[ei]s",
  "blood/immune" = "blood|spleen|thymus|lymph|bone marrow")
CELL_TERMS <- c(
  "granule neuron" = "granule (neuron|cell)|\\bGNPs?\\b|\\bCGNs?\\b", "Purkinje" = "purkinje",
  "interneuron" = "interneuron", "astrocyte" = "astrocyt|astrogli", "oligodendrocyte" = "oligodendro|\\bOPCs?\\b",
  "neuron" = "\\bneuron", "neural progenitor" = "(neural|neuronal) (progenitor|precursor|stem)|radial glia|neuroblast",
  "microglia" = "microgli", "endothelial" = "endotheli", "epithelial" = "epitheli|keratinocyt",
  "macrophage" = "macrophage|monocyt", "lymphocyte" = "lymphocyt|\\b[TB][ -]cells?\\b",
  "cardiomyocyte" = "cardiomyocyt", "fibroblast" = "fibroblast", "stem cell" = "stem cell|\\bi?PSCs?\\b|\\bESCs?\\b")
PATHWAY_TERMS <- c(
  "Wnt" = "\\bwnt", "Hedgehog" = "hedgehog|\\bshh\\b", "Notch" = "\\bnotch",
  "TGF-beta/BMP" = "\\btgf|\\bbmp", "MAPK/ERK" = "mapk|\\berk", "PI3K/AKT/mTOR" = "pi3k|\\bakt|mtor",
  "cAMP/PKA" = "\\bcamp\\b|\\bpka\\b", "Calcium" = "calcium|\\bca2\\+", "NF-kB" = "\\bnf-?.{1,2}b\\b",
  "JAK/STAT" = "\\bjak|\\bstat[0-9]?\\b", "Hippo/YAP" = "hippo|\\byap",
  "p53/apoptosis" = "\\bt?p53|apopto", "cell cycle" = "cell cycle|\\bcyclin")

# UniProt keywords about how a protein was studied or modified, not what it does
SKIP_KEYWORDS <- c("3D-structure", "Acetylation", "Alternative initiation", "Alternative promoter usage",
  "Alternative splicing", "Coiled coil", "Cytoplasm", "Direct protein sequencing", "Disulfide bond",
  "Glycoprotein", "Hydroxylation", "Isopeptide bond", "Lipoprotein", "Membrane", "Methylation",
  "Nucleus", "Palmitate", "Phosphoprotein", "Prenylation", "Proteomics identification", "Reference proteome",
  "Repeat", "Signal", "Signal-anchor", "Transmembrane", "Transmembrane helix", "Ubl conjugation",
  "Disease variant", "Secreted", "Cell membrane")

# Class suggested by UniProt keywords, for genes the LLM left as "other".
# Checked in order, so the more specific classes come first.
KEYWORD_CLASSES <- list(
  "ribosome/translation" = c("Ribosomal protein", "Initiation factor", "Elongation factor",
    "Protein biosynthesis", "Translation regulation"),
  "chaperone" = "Chaperone",
  "chromatin regulator" = "Chromatin regulator",
  "DNA replication/repair" = c("DNA replication", "DNA replication inhibitor", "DNA repair"),
  "RNA-binding/processing" = c("mRNA processing", "mRNA splicing", "mRNA transport", "rRNA processing",
    "tRNA processing", "Ribosome biogenesis", "Nonsense-mediated mRNA decay", "RNA-binding"),
  "apoptosis regulator" = c("Apoptosis", "Necrosis"),
  "centrosome/cilium" = "Cilium biogenesis/degradation",
  "cell cycle regulator" = c("Cell cycle", "Cell division", "Mitosis", "Kinetochore"),
  "membrane trafficking" = c("Protein transport", "ER-Golgi transport", "Exocytosis", "Endocytosis"),
  "immune/antigen recognition" = c("Immunity", "Innate immunity", "Adaptive immunity"),
  "adhesion molecule" = "Cell adhesion")

class_from_keywords <- function(keywords) {
  vapply(keywords, function(k) {
    hit <- vapply(KEYWORD_CLASSES, function(w) any(w %in% split_list(k)), TRUE)
    if (any(hit)) names(KEYWORD_CLASSES)[which(hit)[1]] else NA_character_
  }, "", USE.NAMES = FALSE)
}

term_matrix <- function(text, terms, prefix) {
  text[is.na(text)] <- ""
  m <- vapply(terms, function(p) as.integer(grepl(p, text, ignore.case = TRUE, perl = TRUE)),
    integer(length(text)))
  matrix(m, nrow = length(text), dimnames = list(NULL, paste0(prefix, names(terms))))
}

keyword_matrix <- function(keywords, min_genes = 5, max_share = 0.4) {
  lists <- lapply(keywords, function(k) setdiff(split_list(k), SKIP_KEYWORDS))
  n <- table(unlist(lists))
  keep <- names(n)[n >= min_genes & n <= max_share * length(keywords)]
  m <- vapply(keep, function(k) vapply(lists, function(l) as.integer(k %in% l), 1L),
    integer(length(keywords)))
  matrix(m, nrow = length(keywords), dimnames = list(NULL, if (length(keep)) paste0("KW:", keep)))
}

# `ann` needs protein_class, subcellular, tissues, cell_types and pathways, and
# optionally uniprot_location and uniprot_keywords.
# Classes such as "other" get no column: sharing a lack of information is not a
# similarity between two genes.
build_features <- function(ann, use_uniprot_keywords = TRUE) {
  classes <- setdiff(PROTEIN_CLASSES, UNINFORMATIVE_CLASSES)
  class_mat <- outer(ann$protein_class, classes, function(a, b) as.integer(!is.na(a) & a == b))
  colnames(class_mat) <- paste0("PC:", classes)
  location <- paste(ann$subcellular, if (!is.null(ann$uniprot_location)) ann$uniprot_location)
  m <- cbind(class_mat,
    term_matrix(location, LOCATION_TERMS, "Loc:"),
    term_matrix(ann$tissues, TISSUE_TERMS, "Tiss:"),
    term_matrix(ann$cell_types, CELL_TERMS, "Cell:"),
    term_matrix(ann$pathways, PATHWAY_TERMS, "PW:"),
    if (use_uniprot_keywords && !is.null(ann$uniprot_keywords)) keyword_matrix(ann$uniprot_keywords))
  rownames(m) <- ann$gene_symbol
  m
}

# Why a gene is left out of the clustering, or NA if it is included.
# Tissue and cell type show where a gene was seen, not what it does, so on
# their own they are not enough.
exclusion_reason <- function(ann, features, min_features = 3) {
  functional <- rowSums(features[, !grepl("^(Tiss|Cell):", colnames(features)), drop = FALSE])
  dplyr::case_when(
    ann$protein_class %in% "pseudogene" ~ "pseudogene",
    ann$protein_class %in% "uncharacterized" ~ "function unknown",
    ann$evidence_basis %in% "none" ~ "no usable evidence",
    functional == 0 | rowSums(features) < min_features ~ "too little information",
    TRUE ~ NA_character_)
}
