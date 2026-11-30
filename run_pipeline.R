# Harvey pupil pipeline, adapted from Wyatt Sterzing's preprocessing scripts.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript run_pipeline.R path/to/config.R", call. = FALSE)
}

runner <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(runner)), "R", "pipeline.R"))
config <- new.env()
sys.source(args[[1]], envir = config)
if (!is.list(config$settings)) {
  stop("The config file must define a settings list.", call. = FALSE)
}
do.call(run_pipeline, config$settings)
