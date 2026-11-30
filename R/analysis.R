within_block_z <- function(values, blocks) {
  ave(values, blocks, FUN = function(x) {
    spread <- sd(x, na.rm = TRUE)
    if (!is.finite(spread) || spread == 0) return(rep(NA_real_, length(x)))
    (x - mean(x, na.rm = TRUE)) / spread
  })
}

fit_behavior_model <- function(data, id, analysis, outcome, predictor, binary = FALSE,
                               adjust_block = TRUE) {
  terms <- c(outcome, predictor, "block")
  data <- data[complete.cases(data[terms]), , drop = FALSE]
  if (is.factor(data[[predictor]])) data[[predictor]] <- droplevels(data[[predictor]])
  result <- data.frame(subID = id, analysis = analysis, outcome = outcome, predictor = predictor,
                       n = nrow(data), blocks = length(unique(data$block)),
                       block_adjusted = FALSE, estimate = NA_real_,
                       std_error = NA_real_, statistic = NA_real_, p_value = NA_real_,
                       status = "insufficient variation")
  if (length(unique(data[[outcome]])) < 2L || length(unique(data[[predictor]])) < 2L) {
    return(result)
  }
  result$block_adjusted <- adjust_block && result$blocks > 1L
  predictors <- if (result$block_adjusted) c(predictor, "factor(block)") else predictor
  formula <- reformulate(predictors, outcome)
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(
    if (binary) glm(formula, data = data, family = binomial()) else lm(formula, data = data),
    warning = function(warning) {
      warnings <<- c(warnings, conditionMessage(warning))
      invokeRestart("muffleWarning")
    }
  ), error = identity)
  if (inherits(fit, "error")) {
    result$status <- conditionMessage(fit)
    return(result)
  }
  if (df.residual(fit) <= 0L) {
    result$status <- "no residual degrees of freedom"
    return(result)
  }
  coefficients <- coef(summary(fit))
  coefficient <- if (is.factor(data[[predictor]])) {
    paste0(predictor, levels(data[[predictor]])[[2]])
  } else predictor
  if (!coefficient %in% rownames(coefficients)) {
    result$status <- "predictor is not estimable"
    return(result)
  }
  result[1, c("estimate", "std_error", "statistic", "p_value")] <-
    as.list(coefficients[coefficient, 1:4])
  result$status <- if (length(warnings)) paste(unique(warnings), collapse = " | ") else "ok"
  result
}

analyze_participant <- function(data, id, fixation_outcomes) {
  usable_rt <- with(data, which(correct == 1 & tooLate == 0 & tooEarly == 0 &
                                 fixBreak == 0 & is.finite(RT)))
  data$RT_clean <- NA_real_
  data$RT_clean[usable_rt] <- data$RT[usable_rt]
  rt <- data[usable_rt, , drop = FALSE]
  rt$late_pupil_z <- within_block_z(rt$late_pupil, rt$block)
  rt$pupil_change_z <- within_block_z(rt$pupil_baselined, rt$block)
  continuous_results <- rbind(
    fit_behavior_model(rt, id, "continuous_pupil", "RT_clean", "late_pupil_z",
                       adjust_block = FALSE),
    fit_behavior_model(rt, id, "continuous_pupil", "RT_clean", "pupil_change_z")
  )

  data$late_pupil_z <- within_block_z(data$late_pupil, data$block)
  data$pupil_state <- factor(
    ifelse(data$late_pupil_z >= 0, "Above mean", "Below mean"),
    levels = c("Below mean", "Above mean")
  )
  outcomes <- c("RT_clean", "correct", fixation_outcomes)
  tonic_results <- lapply(outcomes, function(outcome) {
    fit_behavior_model(data, id, "tonic_state", outcome, "pupil_state",
                       binary = outcome != "RT_clean")
  })

  cells <- split(data, list(data$block, data$pupil_state), drop = TRUE)
  summaries <- lapply(cells, function(cell) {
    do.call(rbind, lapply(outcomes, function(outcome) {
      observed <- cell[[outcome]][!is.na(cell[[outcome]])]
      data.frame(subID = id, block = cell$block[[1]], pupil_state = cell$pupil_state[[1]],
                 outcome = outcome, n_trials = nrow(cell), n_observed = length(observed),
                 mean = if (length(observed)) mean(observed) else NA_real_)
    }))
  })
  list(models = do.call(rbind, c(list(continuous_results), tonic_results)),
       summaries = do.call(rbind, summaries))
}

read_analysis_trials <- function(trial_path) {
  header <- read.delim(trial_path, nrows = 0, check.names = FALSE)
  classes <- rep(NA_character_, ncol(header))
  classes[names(header) == "subID"] <- "character"
  trials <- read.delim(trial_path, check.names = FALSE, colClasses = classes)
  validate_keys(trials, trial_path)
}

binary_values <- function(x, column) {
  value <- tolower(as.character(x))
  if (any(!is.na(value) & !value %in% c("0", "1", "false", "true"))) {
    stop("Expected a binary outcome or flag in ", column, ".", call. = FALSE)
  }
  ifelse(is.na(value), NA_integer_, as.integer(value %in% c("1", "true")))
}

run_behavior_analysis <- function(trial_path, output_dir) {
  trials <- read_analysis_trials(trial_path)
  required <- c("late_pupil", "pupil_baselined", "RT", "correct", "tooLate",
                "tooEarly", "fixBreak", "behavior_matched")
  require_columns(trials, required, "Onset-method analysis trials")
  trials <- trials[which(trials$behavior_matched), , drop = FALSE]
  if (!nrow(trials)) stop("No QC-passing trials match behavioral data.", call. = FALSE)
  fixation_outcomes <- intersect(c("first_ia_valid_zone", "first_ia_on_target"), names(trials))
  for (column in c("correct", "tooLate", "tooEarly", "fixBreak", fixation_outcomes)) {
    trials[[column]] <- binary_values(trials[[column]], column)
  }
  groups <- split(trials, trials$subID)
  results <- Map(analyze_participant, groups, names(groups), MoreArgs = list(fixation_outcomes))
  models <- do.call(rbind, lapply(results, "[[", "models"))
  summaries <- do.call(rbind, lapply(results, "[[", "summaries"))
  if (is.null(summaries)) {
    summaries <- data.frame(subID = character(), block = integer(), pupil_state = character(),
                            outcome = character(), n_trials = integer(), n_observed = integer(),
                            mean = numeric())
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir) || length(list.files(output_dir, all.files = TRUE, no.. = TRUE))) {
    stop("Use a new or empty output directory: ", output_dir, call. = FALSE)
  }
  stage <- tempfile(".analysis-", tmpdir = output_dir)
  if (!dir.create(stage)) stop("Cannot create temporary output folder.", call. = FALSE)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  write_tsv(models, file.path(stage, "model_coefficients.tsv"))
  write_tsv(summaries, file.path(stage, "tonic_state_summary.tsv"))
  final <- file.path(output_dir, "analysis")
  if (!file.rename(stage, final)) stop("Could not move results to ", final, call. = FALSE)
  invisible(models)
}
