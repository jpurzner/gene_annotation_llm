# gene_annotation_llm

Config-driven pipeline for **functional annotation of arbitrary gene lists**
using a mix of structured databases (UniProt, MGI knockout phenotypes) and
**LLM-based extraction from PubMed abstracts**. Produces a one-row-per-gene
table with citations + a publication-ready UMAP figure.

The motivation is that GO/KEGG enrichment is great for finding broad themes
but misses the specific biology of individual genes — *what does this gene
do, what happens when you knock it out, is it functionally linked to my
disease of interest*. An LLM with the right prompt and the right text can
answer those questions across hundreds of genes in parallel.

## What you provide

1. **A gene list** — CSV/TSV with at minimum a `gene_symbol` column.
   Optionally also a human ortholog column and any pass-through metadata.

2. **A YAML config** — which datasets to pull, your **tiered PubMed search
   strategy** (most specific terms first), how many clusters to make, and
   the **biological context + focus** to give the agents.

3. **An Anthropic API key** (or do the agent step manually with any LLM).

## What you get

```
output/<study_name>/
├── annotations_<study>.xlsx              ← main deliverable
│   ├── Gene Annotations  (one row per gene, 23 columns of structured
│   │                     biology + PubMed URL list + tier1 paper titles)
│   ├── Cluster Summaries
│   └── Run Info
├── umap_<study>.pdf                      ← publication figure
├── combined_annotations_<study>.csv      ← raw merged data
├── batches_<study>/                      ← intermediate batch files
└── uniprot_*.tsv, *_phenotypes.csv, ...  ← cached source data
```

## Quick start

```bash
# 1. Install
git clone https://github.com/jpurzner/gene_annotation_llm.git
cd gene_annotation_llm
Rscript -e 'install.packages(c("yaml","optparse","tidyverse","rentrez","xml2","openxlsx","uwot","irlba","cluster","ggrepel","ggforce","scales"))'
pip install anthropic pyyaml

# 2. Configure
cp config_example.yaml my_config.yaml
# edit my_config.yaml — point at your gene list, tweak the tier terms,
# write your context + focus paragraphs

# 3. Run
export ANTHROPIC_API_KEY=sk-...
Rscript R/run_pipeline.R --config my_config.yaml --step fetch
Rscript R/run_pipeline.R --config my_config.yaml --step pubmed   # ~5 min per 100 genes
Rscript R/run_pipeline.R --config my_config.yaml --step batches
python python/run_agents.py --config my_config.yaml              # ~2-5 min per batch, parallel
Rscript R/run_pipeline.R --config my_config.yaml --step merge
Rscript R/run_pipeline.R --config my_config.yaml --step figure
```

Or one shot with manual pause:
```bash
Rscript R/run_pipeline.R --config my_config.yaml --step all
# ... when prompted, run the agent step ...
Rscript R/run_pipeline.R --config my_config.yaml --step merge
```

## Configuration reference

See `config_example.yaml` for every option with inline comments, and the two
worked examples in `examples/`:

- `examples/config_cerebellar_diff.yaml` — neuronal differentiation focus
- `examples/config_proliferation.yaml` — cell-cycle focus

The most important things to customize:

### Tiered PubMed search
```yaml
pubmed:
  tiers:
    - name: "Tier1_most_specific"
      terms: ["your specific topic", "narrow synonym"]
    - name: "Tier2_field"
      terms: ["broader field"]
    - name: "Tier6_general"
      terms: []   # empty = no filter
```
For each gene, the pipeline queries PubMed with `(gene OR ortholog) AND (tier terms)`,
collects unique PMIDs tier by tier until it has `max_papers_per_gene` papers,
then fetches abstracts. The tier each paper came from is preserved so the
final Excel can prefer Tier 1 paper titles for the "what's this gene
relevant to" column.

### Agent context + focus
The agent prompt gets your study-specific context spliced in:
```yaml
agent:
  context: |
    Brief description of your gene set.
  focus: |
    What the agent should pay attention to in the abstracts.
```

### Clustering
```yaml
clustering:
  k: 10              # try the elbow plot helper if unsure
```

## How the pipeline works

```
  gene list ──►  UniProt    │
                MGI         │   each gene's
                phenotypes  │ ──► text bundle ──► LLM agent ──► structured TSV
                tiered      │   (one per batch                  (17 fields)
                PubMed      │    of ~22 genes)
                            │
                            ▼
                       merge + cluster (k-means on agent feature matrix)
                            │
                            ▼
                       Excel + UMAP
```

## Manual agent step (if you don't want to use the Claude API)

After `step batches`, you'll have files like:
```
output/<study>/batches_<study>/
├── batch_01.txt           ← gene text bundles
├── batch_02.txt
├── ...
└── agent_prompt.md        ← the prompt the LLM should use
```

For each batch:
1. Paste `agent_prompt.md` then `batch_NN.txt` into your preferred LLM
2. Save the TSV reply as `batch_NN_results.tsv` in the same directory

Then run `step merge` to assemble everything.

## Requirements

- R ≥ 4.2 with: `yaml`, `optparse`, `tidyverse`, `rentrez`, `xml2`, `openxlsx`,
  `uwot`, `irlba`, `cluster`, `ggrepel`, `ggforce`, `scales`
- Python ≥ 3.9 with: `anthropic`, `pyyaml` (only needed if using the
  automated agent runner)
- An Anthropic API key (or any LLM if running the agent step manually)
- Internet access for the UniProt, MGI, and PubMed downloads

## License

MIT
