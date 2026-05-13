# Pipeline architecture

## Step-by-step

### Step 1 — Fetch external data (`R/01_fetch_external_data.R`)

Downloads two structured resources keyed to your species:

- **UniProt Swiss-Prot** functions for `mouse` (taxid 10090) or `human`
  (taxid 9606). Each gene gets a curated 1-2 sentence function description
  from the `CC FUNCTION` field.
- **MGI** (`MGI_GenePheno.rpt` + `VOC_MammalianPhenotype.rpt` + `MRK_List2.rpt`)
  — mouse knockout phenotypes from the literature. Auto-skipped for human.

Output: `uniprot_functions_<study>.csv`, `mgi_phenotypes_<study>.csv`.

### Step 2 — Tiered PubMed (`R/02_fetch_pubmed.R`)

For each gene, queries PubMed with `(gene_symbol OR ortholog) AND (tier_terms)`,
walking down your tier list until `max_papers_per_gene` PMIDs are collected.
PMIDs are then batch-fetched via E-utilities and parsed.

This is the slowest step (~ 0.4 s/gene/tier, NCBI rate-limited). The
intermediate `pmid_assignments.rds` and `abstracts_raw.rds` files are cached
so re-runs are free.

### Step 3 — Prepare batches (`R/03_prepare_batches.R`)

Groups genes into batches of `agent.batch_size` and writes one text file per
batch containing, for each gene:
- Description, metadata pass-through, human ortholog
- UniProt function (≤ 1500 chars)
- MGI phenotype terms (≤ 800 chars)
- Up to 10 abstracts × 500 chars each, separated by `---`

Also writes `agent_prompt.md` — the prompt that should be sent to the LLM,
with `{CONTEXT}` and `{FOCUS}` filled in from the config.

### Step 4 — LLM agents (`python/run_agents.py` or manual)

Each batch goes to an LLM with the prompt. The LLM must reply with a TSV
header + one row per gene, populating the 17 standardized columns. The
Python runner parallelizes this against the Anthropic API.

### Step 5 — Merge + Excel (`R/04_merge_and_excel.R`)

- Lenient TSV parser that handles common LLM formatting quirks
  (overflow tabs in the summary column, missing columns) — collapses overflow
  into the last column rather than dropping the row.
- Builds a feature matrix from agent columns: protein class one-hot +
  multi-label flags for subcellular / tissue / cell type / pathway
  vocabularies.
- PCA → UMAP → k-means clustering at the configured `k`.
- Joins citations (PMIDs + URLs) sourced from `pmid_assignments.rds`.
- Writes a multi-sheet Excel: Gene Annotations / Cluster Summaries / Run Info.

### Step 6 — UMAP figure (`R/05_umap_figure.R`)

`ggforce::geom_mark_hull` with the cluster as fill (one color per cluster)
and points colored by protein class. Hull labels carry the cluster ID +
the top dominant terms. Example genes labeled per cluster, plus any user-
specified highlight genes. Side-padded coordinate system spreads labels
horizontally rather than stacking them top/bottom.

## File flow

```
config.yaml
  │
  ▼
gene_list.csv ─────────────────────────────────┐
  │                                            │
  ▼                                            │
[step 1] uniprot_functions.csv                 │
         mgi_phenotypes.csv                    │
  │                                            │
  ▼                                            │
[step 2] pmid_assignments.rds                  │
         abstracts_raw.rds                     │
         compiled_text.rds                     │
  │                                            │
  ▼                                            │
[step 3] batches_<study>/batch_NN.txt          │
         batches_<study>/agent_prompt.md       │
  │                                            │
  ▼                                            │
[step 4] batches_<study>/batch_NN_results.tsv  │
  │                                            │
  ▼                                            │
[step 5] combined_annotations.csv  ◄───────────┘
         annotations.xlsx
  │
  ▼
[step 6] umap.pdf
```

## Customizing the schema

The 17 agent fields are defined in `R/utils.R::AGENT_FIELDS`. If you want a
different schema:

1. Edit `AGENT_FIELDS` (must match the order used by the agent prompt).
2. Edit `prompts/agent_prompt_template.md` so the agent knows what columns
   to write.
3. Edit the feature-matrix construction in `R/04_merge_and_excel.R` if you
   want to cluster on different fields.

## Customizing the protein class vocabulary

In `R/utils.R::PROTEIN_CLASSES`. Any class not in this list will be coerced
to `"other"` for clustering and figure coloring.

## Tips

- **Start small.** Run the pipeline on 20-50 genes first to confirm your
  tier terms are picking up the right papers. The PubMed step on 20 genes
  takes ~2 minutes vs. ~90 min for 800.
- **Bigger k is fine if it's biologically meaningful.** Use the elbow /
  silhouette helper to pick. We've seen `k = 10` work well for ~500 genes.
- **The agents are stochastic.** Re-running on the same batches will give
  slightly different outputs. If you re-run, the lenient parser will
  forgive most variations.
- **Cache everything.** Once `abstracts_raw.rds` exists, future runs that
  only change clustering or the figure don't need internet.
