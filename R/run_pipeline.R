# Top-level orchestrator. Runs the chosen step(s).
# Usage: Rscript R/run_pipeline.R --config CONFIG --step STEP
#   STEP = fetch | pubmed | batches | merge | figure | all (skips agents)
#   STEP = agents-instructions   (prints how to run agents)

suppressMessages(library(optparse))
opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"),
  make_option("--step",   type = "character", default = "all"))))

run <- function(s) system(paste("Rscript R/", s, " --config ", opt$config, sep = ""))

step <- opt$step
if (step %in% c("fetch", "all")) run("01_fetch_external_data.R")
if (step %in% c("pubmed", "all")) run("02_fetch_pubmed.R")
if (step %in% c("batches", "all")) run("03_prepare_batches.R")

if (step == "agents-instructions" || step == "all") {
  cat("\n==== AGENT STEP ====\n")
  cat("Now run the LLM agents on each batch file. Two options:\n\n")
  cat("Option A (automated, Claude API):\n")
  cat("  python python/run_agents.py --config", opt$config, "\n\n")
  cat("Option B (manual):\n")
  cat("  For each batch_NN.txt in <out_dir>/batches_<study>/:\n")
  cat("  1. Open the file and the matching agent_prompt.md\n")
  cat("  2. Paste them into your preferred LLM (Claude, GPT, etc)\n")
  cat("  3. Save the TSV reply as batch_NN_results.tsv\n\n")
  if (step == "all") cat("Re-run with --step merge once results are in.\n")
}

if (step %in% c("merge", "all")) {
  results_dir <- file.path(yaml::read_yaml(opt$config)$study$out_dir,
    paste0("batches_", yaml::read_yaml(opt$config)$study$name))
  res <- length(list.files(results_dir, pattern = "_results\\.tsv$"))
  if (res == 0) {
    cat("\nNo batch result TSVs found in", results_dir, "yet — skipping merge.\n")
    cat("After the agent step is complete, re-run with --step merge\n")
  } else {
    run("04_merge_and_excel.R")
  }
}

if (step %in% c("figure", "all")) {
  res <- file.exists(file.path(yaml::read_yaml(opt$config)$study$out_dir,
    paste0("combined_annotations_", yaml::read_yaml(opt$config)$study$name, ".csv")))
  if (res) run("05_umap_figure.R")
  else cat("Run merge step first.\n")
}

cat("\n=== Pipeline run complete ===\n")
