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
`max_papers_in_prompt` papers with title and PMID.

Papers are sorted by how much they concern the gene (`R/papers.R`):

| Focus | Meaning | Shown |
|---|---|---|
| about | gene in the title, or named 3+ times | whole |
| mention | named once or twice | sentences naming it, plus the closing one |
| list | only named in lists of 5+ gene symbols | same |
| unnamed | none of its names are in the text | whole, as a last resort |

Papers that are not about the gene only fill in up to `min_papers_in_prompt`.
Text longer than `max_chars_per_abstract` loses its middle, because findings come
at the end.

- Metadata columns are never written here.
- Genes with no text at all are not sent. The merge step labels them.
- If a batch the LLM has already read is about to change, its text, prompt,
  replies and results move together to `superseded_<date>/`.

### 4. LLM (`python/run_agents.py`, or by hand)

Replies are constrained to a JSON schema and checked before a results file is
written. Genes missing from a reply are asked for again. A reply that is cut off
or refused is retried in halves, so one gene cannot cost a whole batch.

`batch_NN_calls.jsonl` gets one line per request: time, model, effort, the full
prompt and gene text sent, and the raw reply, including replies that were
rejected. Lines are only ever added, so `--force` keeps the earlier replies.
Replies made by hand are not logged.

Each valid answer is also stored in `llm_answers_<study>.jsonl` under a hash of
the gene's text, prompt, schema, model and effort, and reused while none of those
change. `--batch` sends everything as one Message Batch at half price; its ID is
kept in `pending_message_batch.json` until the results are in, so an interrupted
run collects the same batch. Requests that fail in it are asked again normally.

### 5. Merge, cluster, Excel (`R/04_merge_and_excel.R`)

- Rows with the wrong number of cells are rejected.
- `llm_text_<study>/<gene>.txt` is written for each annotated gene: the text the
  LLM was given, then its answer. The folder is rebuilt on every merge.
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
