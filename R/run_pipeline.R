# Top-level orchestrator. Runs the chosen step(s) from the repository root.
# Usage: Rscript R/run_pipeline.R --config CONFIG --step STEP [--allow-missing]
#   STEP = fetch | pubmed | batches | merge | figure | all
#   `all` stops after `batches` if the LLM step has not been run yet.
# Exits with a non-zero status as soon as a step fails.

suppressPackageStartupMessages(library(optparse))
source("R/utils.R")
opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"),
  make_option("--step", type = "character", default = "all"),
  make_option("--allow-missing", action = "store_true", default = FALSE,
    dest = "allow_missing", help = "Merge even if some genes have no LLM result"))))

SCRIPTS <- c(fetch = "01_fetch_external_data.R", pubmed = "02_fetch_pubmed.R",
  batches = "03_prepare_batches.R", merge = "04_merge_and_excel.R",
  figure = "05_umap_figure.R")
if (!opt$step %in% c(names(SCRIPTS), "all"))
  stop("Unknown --step '", opt$step, "'. Use one of: ",
    paste(c(names(SCRIPTS), "all"), collapse = ", "))
cfg <- load_config(opt$config)

run <- function(step) {
  args <- c(file.path("R", SCRIPTS[[step]]), "--config", opt$config,
    if (step == "merge" && opt$allow_missing) "--allow-missing")
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(args))
  if (status != 0) {
    cat("\n=== Step '", step, "' FAILED (exit status ", status, ") ===\n", sep = "")
    quit(save = "no", status = 1)
  }
}

if (opt$step != "all") {
  run(opt$step)
} else {
  for (step in c("fetch", "pubmed", "batches")) run(step)
  if (length(list.files(batch_dir(cfg), pattern = "_results\\.tsv$")) == 0) {
    cat("\n==== LLM STEP ====\n",
      "Run the LLM on the batch files, then re-run with --step merge and --step figure.\n\n",
      "Automated (Claude API):\n",
      "  python python/run_agents.py --config ", opt$config, "\n\n",
      "Manual: for each batch_NN.txt in ", batch_dir(cfg), ",\n",
      "  give your LLM agent_prompt_manual.md followed by the batch file, and save the\n",
      "  TSV reply as batch_NN_results.tsv in the same directory.\n", sep = "")
    quit(save = "no", status = 0)
  }
  for (step in c("merge", "figure")) run(step)
}
cat("\n=== Done ===\n")
