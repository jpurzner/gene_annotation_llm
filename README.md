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
   the **biological context + focus** to give the LLM.

3. **Access to the Claude API** (or do the LLM step by hand with any model).

## What you get

```
output/<study_name>/
├── annotations_<study>.xlsx              ← main deliverable
│   ├── Gene Annotations   (one row per gene, with the papers behind it)
│   ├── Cluster Summaries
│   ├── Not Clustered      (genes left out of the UMAP, and why)
│   └── Run Info
├── umap_<study>.pdf                      ← publication figure
├── combined_annotations_<study>.csv      ← everything, for further analysis
├── gene_info_<study>.csv                 ← current symbols, UniProt, phenotypes
├── llm_text_<study>/<gene>.txt           ← what the LLM read and answered, per gene
├── batches_<study>/                      ← LLM prompts, raw replies, earlier runs
├── llm_answers_<study>.jsonl             ← stored answers, reused by later runs
└── uniprot_*.tsv, MGI_*.rpt, ...         ← cached source data
```

## Quick start

```bash
# 1. Install
git clone https://github.com/jpurzner/gene_annotation_llm.git
cd gene_annotation_llm
Rscript -e 'install.packages(c("yaml","optparse","tidyverse","rentrez","xml2","openxlsx","uwot","cluster","ggrepel","ggforce","concaveman","scales"))'
pip install anthropic pyyaml

# 2. Configure
cp config_example.yaml my_config.yaml
# edit my_config.yaml — point at your gene list, tweak the tier terms,
# write your context + focus paragraphs

# 3. Run, from the repository root
export ANTHROPIC_API_KEY=sk-...      # or sign in with `ant auth login`
Rscript R/run_pipeline.R --config my_config.yaml --step fetch
Rscript R/run_pipeline.R --config my_config.yaml --step pubmed   # ~5 min per 100 genes
Rscript R/run_pipeline.R --config my_config.yaml --step batches
python python/run_agents.py --config my_config.yaml
Rscript R/run_pipeline.R --config my_config.yaml --step merge
Rscript R/run_pipeline.R --config my_config.yaml --step figure
```

`--step all` runs up to the LLM step and stops; run it again afterwards to
finish. Every step exits with an error if it fails, and re-running the PubMed or
LLM step only does what is unfinished.

### Cost

```bash
python python/run_agents.py --config my_config.yaml --estimate   # tokens and price, sends nothing
python python/run_agents.py --config my_config.yaml --batch      # half price, usually under an hour
```

Expect very roughly 300,000 input tokens per 100 genes. The estimate uses this
study's own figures once it has made some calls. To keep the bill down:

- Papers about a gene are shown whole. Papers that only mention it are cut to the
  relevant sentences, and used only when there are few papers about it.
- Answers are stored per gene. Adding genes or changing the batch size only pays
  for genes whose text is new. Changing the prompt, context, focus, model or
  effort asks about every gene again.
- `agent.max_papers_in_prompt` is the setting that matters most.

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
For each gene, the pipeline queries PubMed with `(gene OR ortholog) AND (tier terms)`
and collects papers tier by tier until it has `max_papers_per_gene`. The LLM is
shown up to `agent.max_papers_in_prompt` of them: papers about the gene first,
then by tier.

`gene` covers both the symbol in your list and the current official symbol.
Older synonyms are searched only if those find almost nothing. A free NCBI key
in `ENTREZ_KEY` makes this step about three times faster.

### LLM context + focus
```yaml
agent:
  context: |
    Brief description of your gene set.
  focus: |
    What the LLM should pay attention to in the abstracts.
```
Describe the study, not the result you expect. Columns in `metadata_columns` go
to the output tables but are never shown to the LLM. If it could see which genes
carry H3K27me3, it would write that into the annotations, and testing the
annotations against H3K27me3 would be circular.

### Clustering
```yaml
clustering:
  k: 10
  min_features: 3    # genes with fewer known features are not clustered
```

## Genes of unknown function

Genes with little information look alike because their annotations are equally
empty, and left alone they form a cluster of their own. Four things prevent it:

1. **Current names.** Symbols in your list are matched to MGI (mouse) or UniProt
   (human), so `Fam63b` is looked up as `Mindy2`. The `symbol_status` column
   shows what was renamed.
2. **More evidence.** UniProt family, location and keywords are used along with
   the function text, and the human ortholog fills gaps in the mouse entry.
3. **"Known, but unusual" is kept apart from "unknown".** `other` means the
   function is known and no class fits; `uncharacterized` means it is not known.
   Neither counts as a feature that two genes can share.
4. **Too little information means not clustered.** Pseudogenes, uncharacterized
   genes and genes with too few features are listed in the `Not Clustered` sheet
   with the reason, and counted under the figure.

## How the pipeline works

```
  gene list ──► current   ──► UniProt      │
                symbols       MGI          │     each gene's
                              phenotypes   │ ──► text bundle ──► LLM ──► checked
                              tiered       │     (~22 genes               table
                              PubMed       │      per batch)
                                           │
                                           ▼
                  merge ──► set aside genes with too little information
                                           │
                                           ▼
                           cluster the rest ──► Excel + UMAP
```

The LLM must cite the PMIDs behind each annotation, and any PMID it was not
shown is removed. `n_papers_found`, `n_papers_shown` and `n_papers_cited` say how
many papers matched the gene, how many the LLM read, and how many it relied on.

To check an annotation, open the gene's file from the `llm_text_file` column in
the Excel. It holds the exact text the LLM was given, then its answer.

See `docs/pipeline.md` for the details of each step.

## Manual LLM step (without the Claude API)

After `--step batches`, for each `batch_NN.txt` in
`output/<study>/batches_<study>/`:

1. Give your LLM `agent_prompt_manual.md`, then the batch file.
2. Save the reply as `batch_NN_results.tsv` in the same directory.

Then run `--step merge`. It stops if a gene is missing or a row has the wrong
number of cells, because such a row can hold values under the wrong headings.
`--allow-missing` continues without those genes.

## Requirements

- R ≥ 4.2 with: `yaml`, `optparse`, `tidyverse`, `rentrez`, `xml2`, `openxlsx`,
  `uwot`, `cluster`, `ggrepel`, `ggforce`, `concaveman`, `scales`
- Python ≥ 3.10 with: `anthropic`, `pyyaml` (only needed for the automated LLM
  runner)
- Claude API access (or any LLM if running that step by hand)
- Internet access for the UniProt, MGI, and PubMed downloads

## Tests

```bash
Rscript tests/test_pipeline.R      # needs testthat
python -m pytest tests             # needs pytest
```

## License

MIT
