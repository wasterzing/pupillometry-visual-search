# Behavioral analyses adapted from behavAnalysis.R and persistanceAnalysis.R.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript run_analysis.R path/to/analysis_trials.tsv path/to/output", call. = FALSE)
}
runner <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(runner))
source(file.path(root, "R", "pipeline.R"))
source(file.path(root, "R", "analysis.R"))
run_behavior_analysis(args[[1]], args[[2]])
