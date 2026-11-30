behavior_history <- function(behavior) {
  require_columns(behavior, c("isValidTrial", "RT"), "Behavioral history")
  behavior <- behavior[order(behavior$subID, behavior$block, behavior$trialNum), ]
  previous <- c(NA_integer_, seq_len(max(0L, nrow(behavior) - 1L)))
  consecutive <- which(
    behavior$subID == behavior$subID[previous] &
      behavior$block == behavior$block[previous] &
      behavior$trialNum == behavior$trialNum[previous] + 1L
  )
  history <- behavior[trial_key]
  history$prev_valid <- rep(NA_integer_, nrow(history))
  history$prev_RT <- rep(NA_real_, nrow(history))
  history$prev_valid[consecutive] <- binary_values(behavior$isValidTrial, "isValidTrial")[
    previous[consecutive]
  ]
  history$prev_RT[consecutive] <- behavior$RT[previous[consecutive]]
  history
}

prepare_multilevel <- function(trials, behavior, trial_center = 30.5, trial_scale = 20,
                               selection = FALSE) {
  needed <- c("early_pupil", "late_pupil", "early_percent_valid", "late_percent_valid",
              "correct", "tooLate", "fixBreak", "RT", "isValidTrial", "Item",
              "first_fix_on_target_start")
  require_columns(trials, needed, "Onset-method trial table with fixation measures")
  trials <- join_trials(trials, behavior_history(behavior), "history")
  group <- interaction(trials$subID, trials$block, drop = TRUE)
  trials$delta_z <- within_block_z(trials$late_pupil - trials$early_pupil, group)
  trials$trial_c <- (trials$trialNum - trial_center) / trial_scale
  trials$subj <- factor(trials$subID)
  trials$subj_block <- group
  trials$block_f <- factor(trials$block)
  trials$valid_f <- factor(binary_values(trials$isValidTrial, "isValidTrial"),
                           levels = c(0, 1), labels = c("low", "high"))
  trials$category <- factor(trials$Item)
  trials$prev_valid_f <- factor(trials$prev_valid, levels = c(0, 1),
                                labels = c("previous_low", "previous_high"))
  trials$rt_ms <- 1000 * trials$RT
  trials$target_ms <- 1000 * trials$first_fix_on_target_start
  trials$post_ms <- trials$rt_ms - trials$target_ms
  trials$stage_diff_ms <- trials$target_ms - trials$post_ms
  trials$prev_RT_ms <- 1000 * trials$prev_RT
  for (flag in c("correct", "tooLate", "fixBreak")) {
    trials[[flag]] <- binary_values(trials[[flag]], flag)
  }
  if (selection) {
    trials$first_ia_on_target <- binary_values(trials$first_ia_on_target, "first_ia_on_target")
    return(trials[with(trials, which(fixBreak == 0 & is.finite(delta_z) &
                                      !is.na(first_ia_on_target) & !is.na(prev_valid_f))), ])
  }
  clean <- with(trials, which(correct == 1 & tooLate == 0 & fixBreak == 0 &
                               early_percent_valid >= 70 & late_percent_valid >= 70 &
                               is.finite(rt_ms) & is.finite(delta_z) & !is.na(prev_valid_f)))
  trials[clean, , drop = FALSE]
}

fit_multilevel <- function(data, outcome, include_previous_rt = FALSE, binary = FALSE) {
  predictors <- c("delta_z", "valid_f", "category", "trial_c", "block_f", "prev_valid_f")
  if (include_previous_rt) predictors <- c(predictors, "prev_RT_ms")
  data <- droplevels(data[complete.cases(data[c(outcome, predictors)]), , drop = FALSE])
  categorical <- c("valid_f", "category", "block_f", "prev_valid_f")
  if (nlevels(data$subj) < 2L || any(vapply(data[categorical], nlevels, integer(1)) < 2L)) {
    stop("Model for ", outcome, " requires at least two participants and two observed ",
         "levels of each categorical predictor.", call. = FALSE)
  }
  formula <- reformulate(c(predictors, "(1 | subj)", "(1 | subj_block)"), outcome)
  if (binary) {
    if (length(unique(data[[outcome]])) != 2L) stop("Attentional selection needs both outcomes.")
    return(lme4::glmer(formula, data = data, family = binomial(), na.action = na.fail))
  }
  lmerTest::lmer(formula, data = data, REML = FALSE, na.action = na.fail)
}

run_multilevel <- function(trial_path, behavior_path, output_dir, trial_center = 30.5,
                           trial_scale = 20) {
  if (!requireNamespace("lmerTest", quietly = TRUE)) {
    stop("Install lmerTest to run the multilevel models.", call. = FALSE)
  }
  trials <- read_analysis_trials(trial_path)
  if (!is.finite(trial_center) || !is.finite(trial_scale) || trial_scale <= 0) {
    stop("Trial center must be finite and trial scale must be positive.", call. = FALSE)
  }
  behavior <- read_trial_csv(behavior_path)
  data <- prepare_multilevel(trials, behavior, trial_center, trial_scale)
  target <- data[with(data, which(is.finite(target_ms) & target_ms > 0 &
                                    target_ms < rt_ms & is.finite(post_ms))), ]
  previous <- data[is.finite(data$prev_RT_ms), ]
  fits <- list(
    total_rt = fit_multilevel(data, "rt_ms"),
    target_acquisition = fit_multilevel(target, "target_ms"),
    post_fixation = fit_multilevel(target, "post_ms"),
    stage_difference = fit_multilevel(target, "stage_diff_ms"),
    total_rt_previous_rt = fit_multilevel(previous, "rt_ms", include_previous_rt = TRUE)
  )
  if ("first_ia_on_target" %in% names(trials)) {
    selection <- prepare_multilevel(trials, behavior, trial_center, trial_scale, selection = TRUE)
    selection_fit <- tryCatch(fit_multilevel(selection, "first_ia_on_target", binary = TRUE),
                              error = identity)
    if (inherits(selection_fit, "error")) {
      warning("Attentional selection model: ", conditionMessage(selection_fit), call. = FALSE)
    } else {
      fits$target_first_logistic <- selection_fit
    }
  }
  coefficients <- Map(function(fit, model) {
    table <- coef(summary(fit))
    diagnostics <- fit@optinfo$conv$lme4$messages
    binary <- inherits(fit, "glmerMod")
    data.frame(model = model, term = rownames(table),
               scale = if (binary) "log odds" else "milliseconds",
               estimate = table[, 1], std_error = table[, 2],
               df = if (binary) NA_real_ else table[, 3],
               statistic = table[, if (binary) 3 else 4],
               p_value = table[, if (binary) 4 else 5], n = nobs(fit),
               singular = lme4::isSingular(fit), diagnostics = paste(diagnostics, collapse = " | "))
  }, fits, names(fits))
  counts <- Map(function(fit, model) {
    counts <- table(model.frame(fit)$subj)
    data.frame(model = model, subID = names(counts), n = as.integer(counts))
  }, fits, names(fits))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir) || length(list.files(output_dir, all.files = TRUE, no.. = TRUE))) {
    stop("Use a new or empty output directory: ", output_dir, call. = FALSE)
  }
  stage <- tempfile(".multilevel-", tmpdir = output_dir)
  if (!dir.create(stage)) stop("Cannot create temporary output folder.", call. = FALSE)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  write_tsv(do.call(rbind, coefficients), file.path(stage, "fixed_effects.tsv"))
  write_tsv(do.call(rbind, counts), file.path(stage, "trial_counts.tsv"))
  diagnostic <- lapply(fits[!vapply(fits, inherits, logical(1), "glmerMod")], function(fit) {
    data.frame(fitted = fitted(fit), residual = residuals(fit))
  })
  saveRDS(diagnostic, file.path(stage, "linear_residuals.rds"))
  saveRDS(fits, file.path(stage, "models.rds"))
  final <- file.path(output_dir, "multilevel")
  if (!file.rename(stage, final)) stop("Could not move results to ", final, call. = FALSE)
  invisible(fits)
}
