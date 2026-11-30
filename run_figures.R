# Generate example figures and exploratory summaries from pipeline outputs.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop(paste("Usage: Rscript run_figures.R PIPELINE_DIR ANALYSIS_DIR MULTILEVEL_DIR",
             "BEHAVIOR_CSV OUTPUT_DIR"), call. = FALSE)
}
runner <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(runner))
source(file.path(root, "R", "pipeline.R"))
source(file.path(root, "R", "analysis.R"))
source(file.path(root, "R", "figures.R"))
do.call(make_figures, as.list(args))
