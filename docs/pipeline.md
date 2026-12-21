# Pipeline architecture

Run every script from the repository root.

## Steps

### 1. Names and database annotation (`R/01_fetch_external_data.R`)

- **Symbols** are matched to current official symbols, using MGI's marker list
  for mouse and UniProt for human. Each gene is `current`, `renamed`,
  `ambiguous` (an old name shared by several genes, left as it is) or
  `unresolved`. MGI also gives the gene type, e.g. pseudogene or lncRNA.
- **Human orthologs** missing from your list are filled from MGI (mouse only).
- **UniProt** (reviewed entries): function, location, protein family, keywords.
  If the mouse entry has no function text, the human ortholog's is used and
  labelled as such.
- **MGI phenotypes** of mutant mice, joined on MGI ID. Skipped for human.

Output: `gene_info_<study>.csv`. Downloaded files are kept in the output folder;
delete them to fetch newer versions.

### 2. Tiered PubMed (`R/02_fetch_pubmed.R`)

Queries `(symbol OR current symbol OR ortholog) AND (tier terms)`, going down
the tiers until `max_papers_per_gene` papers are found. If fewer than
`min_papers_before_synonyms` turn up, it searches older synonyms too, skipping
short or purely alphabetic ones that match unrelated text.

Searches and records are cached. A search that still fails after four tries stops
the step with a list of genes, instead of passing as "no papers".

Output: `papers_<study>.rds`.

### 3. Batches (`R/03_prepare_batches.R`)

One text file per `agent.batch_size` genes. Each gene gets its names, UniProt
text (up to 1500 characters per field), phenotypes (up to 800) and up to
`max_papers_in_prompt` abstracts with title and PMID. Abstracts longer than
`max_chars_per_abstract` lose their middle, because findings come at the end.

- Metadata columns are never written here.
- Genes with no text at all are not sent. The merge step labels them.
- If a batch changes, its old result file moves to `superseded_<date>/`.

### 4. LLM (`python/run_agents.py`, or by hand)

Replies are constrained to a JSON schema and checked before a results file is
written. Genes missing from a reply are asked for again. A reply that is cut off
or refused is retried in halves, so one gene cannot cost a whole batch.

### 5. Merge, cluster, Excel (`R/04_merge_and_excel.R`)

- Rows with the wrong number of cells are rejected.
- If the LLM chose `other`, a class is taken from UniProt keywords where one
  fits. `class_source` records this.
- Features: protein class, location, tissue, cell type, pathway, and UniProt
  keywords carried by at least 5 genes and at most 40% of them.
- `exclusion_reason()` in `R/features.R` decides which genes are clustered.
- PCA → UMAP → k-means on the UMAP coordinates.

Clusters and the silhouette score describe the UMAP layout. Treat them as a way
to browse the genes, not as statistical evidence of distinct groups.

### 6. Figure (`R/05_umap_figure.R`)

`ggforce::geom_mark_hull` outlines, points coloured by protein class (the 14
most common; the rest are grey), and example genes nearest each cluster centre
plus any `highlight_genes`.

## Changing what the LLM extracts

Edit `prompts/annotation_schema.yaml`. The prompt, the reply schema and the
results parser are all built from it, and new fields appear in the outputs. To
cluster on a new field, add it to `build_features()` in `R/features.R`.

If you add a protein class, consider mapping UniProt keywords to it in
`KEYWORD_CLASSES`, also in `R/features.R`.

## Tips

- Start with 20-50 genes to check that your tiers find the right papers.
- LLM output varies between runs. Keep the batch results with the analysis that
  used them.
