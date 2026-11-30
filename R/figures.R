figure <- function(path, draw, height = 930) {
  png(path, width = 1500, height = height, res = 150, bg = "white")
  on.exit(dev.off())
  par(mar = c(4.4, 4.8, 3.1, 1.3), las = 1, col.axis = "#334155", col.lab = "#16273b")
  draw()
}

effect_plot <- function(labels, estimates, errors, xlab, title) {
  keep <- is.finite(estimates) & is.finite(errors)
  if (!any(keep)) {
    plot.new()
    title(main = title)
    text(0.5, 0.5, "No estimable effects")
    return(invisible(NULL))
  }
  limits <- range(0, estimates[keep] + 1.96 * errors[keep], estimates[keep] - 1.96 * errors[keep])
  if (diff(limits) == 0) limits <- limits + c(-1, 1)
  y <- rev(seq_along(labels))
  plot(estimates, y, type = "n", yaxt = "n", xlim = limits, ylim = range(y) + c(-0.5, 0.5),
       xlab = xlab, ylab = "", main = title, bty = "l")
  axis(2, at = y, labels = labels, tick = FALSE, cex.axis = 0.84)
  abline(v = 0, col = "#a1acb9", lty = 2)
  segments(estimates - 1.96 * errors, y, estimates + 1.96 * errors, y, col = "#287d83", lwd = 2)
  points(estimates, y, pch = 19, col = "#16273b")
}

explore_history <- function(behavior, trials) {
  needed <- c("RT", "correct", "isValidTrial")
  require_columns(behavior, needed, "Behavioral data")
  data <- merge(behavior[c(trial_key, needed)], trials[c(trial_key, "late_pupil")],
                by = trial_key, all.x = TRUE)
  selected <- unique(trials[c("subID", "block")])
  data <- merge(data, selected, by = c("subID", "block"))
  blocks <- split(data, list(data$subID, data$block), drop = TRUE)
  rows <- lapply(blocks, function(block) {
    block <- block[order(block$trialNum), ]
    block$late_pupil_z <- within_block_z(block$late_pupil, block$block)
    ## Look back by trial number so a missing pupil or behavioral row never shifts history.
    for (lag in 1:2) {
      previous <- match(block$trialNum - lag, block$trialNum)
      contiguous <- !is.na(match(block$trialNum - 1L, block$trialNum))
      block[[paste0("previous_valid_", lag)]] <- ifelse(
        contiguous, binary_values(block$isValidTrial, "isValidTrial")[previous], NA_integer_)
      block[[paste0("previous_correct_", lag)]] <- ifelse(
        contiguous, binary_values(block$correct, "correct")[previous], NA_integer_)
    }
    trailing <- function(values, minimum) {
      vapply(block$trialNum, function(trial) {
        window <- match(seq.int(trial - 9L, trial), block$trialNum)
        if (anyNA(window) || sum(is.finite(values[window])) < minimum) return(NA_real_)
        mean(values[window], na.rm = TRUE)
      }, numeric(1))
    }
    block$pupil_10 <- trailing(block$late_pupil_z, 7L)
    block$rt_10 <- trailing(block$RT, 5L)
    block$accuracy_10 <- trailing(binary_values(block$correct, "correct"), 7L)
    block
  })
  correlations <- lapply(rows, function(block) {
    do.call(rbind, lapply(c("rt_10", "accuracy_10"), function(outcome) {
      keep <- is.finite(block$pupil_10) & is.finite(block[[outcome]])
      correlation <- if (sum(keep) > 2L && sd(block$pupil_10[keep]) > 0 &&
                         sd(block[[outcome]][keep]) > 0) {
        cor(block$pupil_10[keep], block[[outcome]][keep])
      } else NA_real_
      data.frame(subID = block$subID[[1]], block = block$block[[1]],
                 outcome = outcome, n_windows = sum(keep), correlation = correlation)
    }))
  })
  data <- do.call(rbind, rows)
  lag_names <- c("previous_valid_1", "previous_valid_2", "previous_correct_1", "previous_correct_2")
  lags <- lapply(lag_names, function(lag) {
    keep <- is.finite(data$late_pupil_z) & !is.na(data[[lag]])
    values <- data$late_pupil_z[keep]
    groups <- data[[lag]][keep]
    do.call(rbind, lapply(0:1, function(value) {
      observed <- values[groups == value]
      data.frame(lag = lag, previous_outcome = value, n = length(observed),
                 mean_z = if (length(observed)) mean(observed) else NA_real_)
    }))
  })
  list(correlations = do.call(rbind, correlations), lags = do.call(rbind, lags))
}

make_figures <- function(pipeline, analysis, multilevel, behavior_path, output) {
  read_tsv <- function(folder, file) read.delim(file.path(folder, file), check.names = FALSE)
  qc <- read_tsv(pipeline, "trial_qc.tsv")
  trials <- read_analysis_trials(file.path(pipeline, "analysis_trials.tsv"))
  coefficients <- read_tsv(analysis, "model_coefficients.tsv")
  mixed <- read_tsv(multilevel, "fixed_effects.tsv")
  residuals <- readRDS(file.path(multilevel, "linear_residuals.rds"))
  history <- explore_history(read_trial_csv(behavior_path), trials)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  figure(file.path(output, "01-preprocessing.png"), function() {
    par(mfrow = c(1, 2))
    hist(qc$early_percent_valid, breaks = seq(0, 100, 5), xlim = c(0, 100),
         main = "Early delay", xlab = "Recorded samples valid (%)",
         ylab = "Trials", col = "#287d83", border = "white")
    abline(v = 70, lty = 2, col = "#b75436", lwd = 2)
    hist(qc$late_percent_valid, breaks = seq(0, 100, 5), xlim = c(0, 100),
         main = "Before search onset", xlab = "Recorded samples valid (%)",
         ylab = "Trials", col = "#287d83", border = "white")
    abline(v = 70, lty = 2, col = "#b75436", lwd = 2)
  })
  figure(file.path(output, "02-participant-rt.png"), function() {
    par(mar = c(4.4, 9.0, 3.1, 1.3))
    model <- coefficients[coefficients$analysis == "continuous_pupil", ]
    participant <- match(model$subID, unique(model$subID))
    predictor <- ifelse(model$predictor == "late_pupil_z", "Late pupil", "Pupil change")
    effect_plot(paste("P", participant, predictor, sep = " "), 1000 * model$estimate,
                1000 * model$std_error, "RT association (ms per pupil SD)",
                "Participant-level reaction time")
  })
  figure(file.path(output, "03-tonic-performance.png"), function() {
    par(mfrow = c(1, 2), mar = c(4.4, 9.0, 3.1, 1.3))
    tonic <- coefficients[coefficients$analysis == "tonic_state", ]
    ids <- unique(tonic$subID)
    rt <- tonic[tonic$outcome == "RT_clean", ]
    effect_plot(paste("Participant", match(rt$subID, ids)), 1000 * rt$estimate,
                1000 * rt$std_error, "Above vs below block mean (ms)", "Reaction time")
    binary <- tonic[tonic$outcome != "RT_clean", ]
    names <- c(correct = "Correct", first_ia_valid_zone = "Valid zone",
               first_ia_on_target = "Target first")
    effect_plot(paste0("P", match(binary$subID, ids), " ", names[binary$outcome]),
                binary$estimate, binary$std_error,
                "Above vs below block mean (log odds)", "Accuracy and first fixation")
  }, height = 1100)
  figure(file.path(output, "04-multilevel-effects.png"), function() {
    par(mar = c(4.4, 13, 3.1, 1.3))
    labels <- c(total_rt = "Total RT", target_acquisition = "Target acquisition",
                post_fixation = "Post-fixation", stage_difference = "Stage difference",
                total_rt_previous_rt = "Total RT, previous RT adjusted",
                target_first_logistic = "Target-first fixation")
    linear <- mixed[mixed$term == "delta_z" & mixed$scale == "milliseconds", ]
    effect_plot(paste0(labels[linear$model], ifelse(linear$singular, " *", "")),
                linear$estimate, linear$std_error, "Timing association (ms per pupil-change SD)",
                "Multilevel timing models")
  })
  logistic <- mixed[mixed$term == "delta_z" & mixed$scale == "log odds", ]
  if (nrow(logistic)) {
    figure(file.path(output, "05-attentional-selection.png"), function() {
      par(mar = c(4.4, 11, 3.1, 1.3))
      label <- if (logistic$singular) "Target-first fixation *" else "Target-first fixation"
      effect_plot(label, logistic$estimate, logistic$std_error,
                  "Association (log odds per pupil-change SD)", "Multilevel attentional selection")
    }, height = 480)
  }
  figure(file.path(output, "06-residual-diagnostics.png"), function() {
    par(mfrow = c(3, 2))
    for (model in names(residuals)) {
      values <- residuals[[model]]
      bins <- split(seq_len(nrow(values)), ceiling(rank(values$fitted, ties.method = "first") /
                                                    nrow(values) * 10))
      centers <- vapply(bins, function(i) median(values$fitted[i]), numeric(1))
      quantiles <- vapply(bins, function(i) quantile(values$residual[i], c(.1, .5, .9)), numeric(3))
      plot(centers, quantiles[2, ], ylim = range(quantiles), pch = 19, col = "#287d83",
           xlab = "Median fitted (ms)", ylab = "Residual percentiles (ms)",
           main = gsub("_", " ", model))
      segments(centers, quantiles[1, ], centers, quantiles[3, ], col = "#287d83")
      abline(h = 0, lty = 2)
    }
    probabilities <- seq(.05, .95, by = .05)
    plot(qnorm(probabilities), quantile(residuals$total_rt$residual, probabilities),
         main = "Total RT normal Q-Q", xlab = "Theoretical quantile", ylab = "Residual quantile",
         col = "#287d83", pch = 19, cex = 0.7)
    qqline(residuals$total_rt$residual, col = "#b75436")
  }, height = 1380)
  write_tsv(history$correlations, file.path(output, "rolling_correlations.tsv"))
  write_tsv(history$lags, file.path(output, "lagged_trial_summary.tsv"))
  figure(file.path(output, "07-exploratory-history.png"), function() {
    par(mfrow = c(1, 2), mar = c(5.3, 4.8, 3.1, 1.3))
    correlations <- split(history$correlations$correlation, history$correlations$outcome)
    boxplot(correlations[c("rt_10", "accuracy_10")], names = c("RT", "Accuracy"),
            ylim = c(-1, 1), col = "#a7d7d8", main = "Trailing 10-trial windows",
            ylab = "Within-block correlation with pupil")
    abline(h = 0, lty = 2)
    lag <- matrix(history$lags$mean_z, nrow = 2)
    barplot(lag, beside = TRUE, col = c("#287d83", "#d59b6a"), border = NA,
            names.arg = c("Valid\nLag 1", "Valid\nLag 2", "Correct\nLag 1", "Correct\nLag 2"),
            cex.names = 0.76,
            main = "Previous-trial outcomes", ylab = "Current late pupil (mean z)")
    legend("topright", c("Invalid / incorrect", "Valid / correct"),
           fill = c("#287d83", "#d59b6a"), bty = "n", cex = 0.72)
  })
}
