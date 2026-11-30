# Multilevel pupil, RT, and target-acquisition models by Wyatt Sterzing.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3L, 5L)) {
  stop(paste("Usage: Rscript run_multilevel.R path/to/analysis_trials.tsv",
             "path/to/behavioural_data.csv path/to/output [trial_center trial_scale]"), call. = FALSE)
}
runner <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(runner))
source(file.path(root, "R", "pipeline.R"))
source(file.path(root, "R", "analysis.R"))
source(file.path(root, "R", "multilevel.R"))
if (length(args) == 5L) {
  run_multilevel(args[[1]], args[[2]], args[[3]], as.numeric(args[[4]]), as.numeric(args[[5]]))
} else {
  run_multilevel(args[[1]], args[[2]], args[[3]])
}
