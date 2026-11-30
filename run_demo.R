# Reproducible synthetic example beginning at the trial-table stage.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript run_demo.R OUTPUT_DIR", call. = FALSE)
runner <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(runner))
for (file in c("pipeline.R", "analysis.R", "multilevel.R", "figures.R")) {
  source(file.path(root, "R", file))
}
output <- args[[1]]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output) || length(list.files(output, all.files = TRUE, no.. = TRUE))) {
  stop("Use a new or empty demo output directory.", call. = FALSE)
}
set.seed(8319)
trials <- expand.grid(trialNum = 1:50, block = 1:4, subID = sprintf("demo-%02d", 1:8),
                      stringsAsFactors = FALSE)
n <- nrow(trials)
participant_shift <- rnorm(8, 0, 0.07)[match(trials$subID, unique(trials$subID))]
block_shift <- rnorm(32, 0, 0.04)[as.integer(interaction(trials$subID, trials$block))]
trials$Item <- sample(c("A", "B", "C"), n, replace = TRUE)
trials$isValidTrial <- rbinom(n, 1, .65)
trials$early_pupil <- rnorm(n, 1000, 30)
trials$pupil_baselined <- rnorm(n, 15, 12)
trials$late_pupil <- trials$early_pupil + trials$pupil_baselined
trials$early_percent_valid <- pmin(100, pmax(0, rnorm(n, 91, 11)))
trials$late_percent_valid <- pmin(100, pmax(0, rnorm(n, 89, 12)))
trials$correct <- rbinom(n, 1, .9)
trials$tooLate <- rbinom(n, 1, .03)
trials$tooEarly <- rbinom(n, 1, .02)
trials$fixBreak <- rbinom(n, 1, .02)
trials$first_ia_on_target <- rbinom(n, 1, plogis(-.3 + .7 * trials$isValidTrial +
                                                 participant_shift + block_shift))
trials$first_ia_valid_zone <- rbinom(n, 1, .65)
trials$first_fix_on_target_start <- pmax(.12, rnorm(n, .43, .09) + block_shift * .4 +
                                          trials$pupil_baselined * .001)
trials$RT <- trials$first_fix_on_target_start +
  pmax(.08, rnorm(n, .38, .06) + participant_shift + block_shift)
trials$first_fix_on_target_start[sample.int(n, 50)] <- NA_real_
trials$keep_trial <- with(trials, early_percent_valid >= 70 & late_percent_valid >= 70)
trials$behavior_matched <- TRUE
trial_path <- file.path(output, "analysis_trials.tsv")
behavior_path <- file.path(output, "behavioural_data.csv")
write.csv(trials[c(trial_key, "isValidTrial", "RT", "correct")], behavior_path, row.names = FALSE)
write_tsv(trials[trials$keep_trial, ], trial_path)
write_tsv(trials[c(trial_key, "early_percent_valid", "late_percent_valid", "keep_trial")],
          file.path(output, "trial_qc.tsv"))
behavior_out <- file.path(output, "participant_models")
mixed_out <- file.path(output, "mixed_models")
run_behavior_analysis(trial_path, behavior_out)
run_multilevel(trial_path, behavior_path, mixed_out)
make_figures(output, file.path(behavior_out, "analysis"), file.path(mixed_out, "multilevel"),
             behavior_path, file.path(output, "figures"))
