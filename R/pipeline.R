trial_key <- c("subID", "block", "trialNum")

require_columns <- function(data, columns, label) {
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop(label, " is missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
}

normalize_id <- function(x) {
  x <- trimws(as.character(x))
  numeric_id <- !is.na(x) & grepl("^[0-9]+$", x)
  x[numeric_id] <- sub("^0+(?=[0-9])", "", x[numeric_id], perl = TRUE)
  x
}

validate_keys <- function(data, label) {
  require_columns(data, trial_key, label)
  data$subID <- normalize_id(data$subID)
  for (column in c("block", "trialNum")) {
    value <- trimws(as.character(data[[column]]))
    if (anyNA(value) || any(!grepl("^[0-9]+$", value))) {
      stop(label, " must have integer ", column, " values.", call. = FALSE)
    }
    data[[column]] <- suppressWarnings(as.integer(value))
  }
  if (anyNA(data[trial_key]) || any(!nzchar(data$subID))) {
    stop(label, " contains missing or invalid trial keys.", call. = FALSE)
  }
  duplicate <- anyDuplicated(data[trial_key])
  if (duplicate) {
    stop(label, " contains a duplicate trial key on data row ", duplicate, ".", call. = FALSE)
  }
  data
}

read_trial_csv <- function(path) {
  header <- read.csv(path, nrows = 0, check.names = FALSE)
  require_columns(header, trial_key, path)
  classes <- rep(NA_character_, ncol(header))
  classes[names(header) %in% trial_key] <- "character"
  data <- read.csv(path, check.names = FALSE, colClasses = classes,
                   na.strings = c("", "NA", "."))
  data <- data[, nzchar(names(data)), drop = FALSE]
  if (anyDuplicated(names(data))) {
    stop(path, " contains duplicate column names.", call. = FALSE)
  }
  validate_keys(data, path)
}

clean_samples <- function(raw, screen_size, log_dir, file_id) {
  prepared <- PupilPre::ppl_prep_data(
    data = raw, Subject = "RECORDING_SESSION_LABEL", Item = "targCat"
  )
  timed <- VWPre::create_time_series(data = prepared, Adjust = 0)
  right_eye <- PupilPre::ppl_select_recorded_eye(
    data = timed, Recording = "R", WhenLandR = "Right"
  )
  on_screen <- PupilPre::recode_off_screen(data = right_eye, ScreenSize = screen_size)
  blink_cleaned <- PupilPre::clean_blink(
    on_screen, BlinkPadding = c(100, 100), Delta = 5, MaxValueRun = 5,
    NAsAroundRun = c(2, 2), LogFile = file.path(log_dir, paste0(file_id, "_blink.rds"))
  )
  cleaned <- PupilPre::clean_artifact(
    blink_cleaned, MADWindow = 100, MADConstant = 2, MADPadding = c(200, 200),
    MahaConstant = 2, Method = "Robust", XandY = TRUE, Second = TRUE,
    MaxValueRun = 5, NAsAroundRun = c(2, 2),
    LogFile = file.path(log_dir, paste0(file_id, "_artifact.rds"))
  )
  list(
    samples = cleaned,
    missing = 100 * c(
      preclean = mean(is.na(on_screen$Pupil)),
      after_blink = mean(is.na(blink_cleaned$Pupil)),
      after_artifact = mean(is.na(cleaned$Pupil))
    )
  )
}

window_summary <- function(pupil, relative_time, start, end, include_end = FALSE) {
  before_end <- if (include_end) relative_time <= end else relative_time < end
  in_window <- which(relative_time >= start & before_end)
  values <- pupil[in_window]
  n_valid <- sum(!is.na(values))
  list(
    n_samples = length(values),
    n_valid = n_valid,
    percent_valid = if (length(values)) 100 * n_valid / length(values) else NA_real_,
    pupil = if (n_valid) mean(values, na.rm = TRUE) else NA_real_
  )
}

summarize_windows <- function(samples, raw, method, sampling_hz = NULL) {
  require_columns(samples, c("Event", "trialNum", "Item", "Pupil"), "Cleaned samples")
  if (!nrow(samples) || anyNA(samples$Event)) {
    stop("Cleaned samples must contain identifiable trial events.", call. = FALSE)
  }
  if (method == "onset") {
    require_columns(samples, "TIMESTAMP", "Cleaned samples")
    require_columns(raw, c("SAMPLE_MESSAGE", "TIMESTAMP", "trialNum"), "Sample report")
    delay <- raw[which(raw$SAMPLE_MESSAGE == "DELAY_ONSET"), ]
    search <- raw[which(raw$SAMPLE_MESSAGE == "SEARCH_ONSET"), ]
  } else {
    require_columns(samples, "Time", "Cleaned samples")
  }

  events <- split(samples, samples$Event, drop = TRUE)
  summaries <- lapply(events, function(event) {
    trial <- unique(event$trialNum)
    item <- unique(event$Item)
    if (length(trial) != 1L || length(item) != 1L) {
      stop("Each pupil event must have one trial number and one item.", call. = FALSE)
    }
    key <- data.frame(Event = as.character(event$Event[[1]]), trialNum = trial, Item = item)
    if (method == "event_end") {
      end_time <- if (any(is.finite(event$Time))) max(event$Time[is.finite(event$Time)]) else NA_real_
      window <- window_summary(event$Pupil, event$Time - end_time, -300, 0, TRUE)
      return(cbind(key, Pupil_avg = window$pupil, total_samples = window$n_samples,
                   usable_samples = window$n_valid,
                   missing_samples = window$n_samples - window$n_valid,
                   percent_missing = 100 - window$percent_valid,
                   percent_usable = window$percent_valid,
                   keep_trial = isTRUE(window$percent_valid >= 50)))
    }

    delay_time <- delay$TIMESTAMP[match(trial, delay$trialNum)]
    search_time <- search$TIMESTAMP[match(trial, search$trialNum)]
    early <- window_summary(event$Pupil, event$TIMESTAMP - delay_time, 0, 200)
    late <- window_summary(event$Pupil, event$TIMESTAMP - search_time, -200, 0)
    names(early) <- paste0("early_", names(early))
    names(late) <- paste0("late_", names(late))
    cbind(key, as.data.frame(c(early, late)),
          delay_onset_found = is.finite(delay_time),
          search_onset_found = is.finite(search_time),
          pupil_baselined = late$late_pupil - early$early_pupil,
          keep_trial = isTRUE(early$early_percent_valid >= 70 &
                              late$late_percent_valid >= 70))
  })
  result <- do.call(rbind, summaries)
  if (!is.null(sampling_hz)) {
    if (method == "onset") {
      result$expected_samples_per_window <- ceiling(200 * sampling_hz / 1000)
      result$early_recorded_percent <- 100 * result$early_n_samples / result$expected_samples_per_window
      result$late_recorded_percent <- 100 * result$late_n_samples / result$expected_samples_per_window
    } else {
      result$expected_samples <- floor(300 * sampling_hz / 1000) + 1L
      result$recorded_percent <- 100 * result$total_samples / result$expected_samples
    }
  }
  result[order(as.integer(result$trialNum)), , drop = FALSE]
}

write_tsv <- function(data, path) {
  text_columns <- which(vapply(data, function(x) is.character(x) || is.factor(x), logical(1)))
  write.table(data, path, sep = "\t", row.names = FALSE, na = "NA",
              quote = text_columns, qmethod = "double", fileEncoding = "UTF-8")
}

join_trials <- function(trials, table, source) {
  # Prefix only overlapping non-key columns to retain both source values.
  overlap <- intersect(setdiff(names(table), trial_key), names(trials))
  names(table)[match(overlap, names(table))] <- paste0(source, "_", overlap)
  flag <- paste0(source, "_matched")
  if (anyDuplicated(names(table)) || flag %in% c(names(table), names(trials)) ||
      length(intersect(setdiff(names(table), trial_key), names(trials)))) {
    stop("Column names in ", source, " conflict after joining.", call. = FALSE)
  }
  table[[flag]] <- rep(TRUE, nrow(table))
  result <- merge(trials, table, by = trial_key, all.x = TRUE, sort = FALSE)
  result[[flag]] <- !is.na(result[[flag]])
  result[order(result$subID, result$block, result$trialNum), , drop = FALSE]
}

run_pipeline <- function(sample_dir, behavior_csv, output_dir, fixation_csv = NULL,
                         method = "onset", participants = NULL, blocks = NULL,
                         screen_size = c(2560, 1440), sampling_hz = NULL) {
  method <- match.arg(method, c("onset", "event_end"))
  if (!is.null(sampling_hz) &&
      (length(sampling_hz) != 1L || !is.numeric(sampling_hz) ||
       !is.finite(sampling_hz) || sampling_hz <= 0)) {
    stop("sampling_hz must be a positive number.", call. = FALSE)
  }
  if (!dir.exists(sample_dir)) stop("Sample folder does not exist: ", sample_dir, call. = FALSE)
  pattern <- "^sample_delay_participant_([0-9]+)_([0-9]+)\\.(xls|tsv|txt)$"
  files <- list.files(sample_dir, pattern = pattern, full.names = TRUE)
  ids <- sub(pattern, "\\1", basename(files))
  block_ids <- sub(pattern, "\\2", basename(files))
  if (anyDuplicated(data.frame(id = normalize_id(ids), block = as.integer(block_ids)))) {
    stop("Multiple sample exports match the same participant and block.", call. = FALSE)
  }
  selected <- rep(TRUE, length(files))
  if (!is.null(participants)) selected <- selected & normalize_id(ids) %in% normalize_id(participants)
  if (!is.null(blocks)) selected <- selected & as.integer(block_ids) %in% blocks
  if (!any(selected)) stop("No sample exports match the configured selection.", call. = FALSE)
  behavior <- read_trial_csv(behavior_csv)
  fixation <- if (!is.null(fixation_csv)) read_trial_csv(fixation_csv)
  if (!requireNamespace("PupilPre", quietly = TRUE)) {
    stop("Install the PupilPre package before running the pipeline.", call. = FALSE)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir) || length(list.files(output_dir, all.files = TRUE, no.. = TRUE))) {
    stop("Use a new or empty output directory: ", output_dir, call. = FALSE)
  }
  stage <- tempfile(".pipeline-", tmpdir = output_dir)
  if (!dir.create(stage)) stop("Cannot create temporary output folder.", call. = FALSE)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  dir.create(file.path(stage, "samples"))
  dir.create(file.path(stage, "logs"))

  results <- lapply(which(selected), function(i) {
    file <- files[[i]]
    id <- paste0("participant_", ids[[i]], "_", block_ids[[i]])
    message("Processing ", basename(file))
    tryCatch({
      raw <- read.delim(file, fileEncoding = "UTF-16LE", check.names = FALSE,
                        na.strings = c(".", "NA", ""))
      require_columns(raw, c("RECORDING_SESSION_LABEL", "targCat", "trialNum"), file)
      if (!nrow(raw)) stop("Sample export is empty.")
      if (length(unique(raw$RECORDING_SESSION_LABEL)) != 1L ||
          anyNA(raw$RECORDING_SESSION_LABEL)) {
        stop("Expected one recording session per export.")
      }
      cleaned <- clean_samples(raw, screen_size, file.path(stage, "logs"), id)
      qc <- summarize_windows(cleaned$samples, raw, method, sampling_hz)
      qc <- validate_keys(cbind(subID = ids[[i]], block = block_ids[[i]], qc), file)
      write_tsv(cleaned$samples, file.path(stage, "samples", paste0(id, "_cleaned.tsv")))
      list(qc = qc, processing = data.frame(
        subID = normalize_id(ids[[i]]), block = as.integer(block_ids[[i]]),
        sample_file = basename(file), raw_rows = nrow(raw), cleaned_rows = nrow(cleaned$samples),
        trials = nrow(qc), kept_trials = sum(qc$keep_trial),
        percent_missing_preclean = cleaned$missing[["preclean"]],
        percent_missing_after_blink = cleaned$missing[["after_blink"]],
        percent_missing_after_artifact = cleaned$missing[["after_artifact"]]
      ))
    }, error = function(error) {
      stop(basename(file), ": ", conditionMessage(error), call. = FALSE)
    })
  })

  qc <- do.call(rbind, lapply(results, "[[", "qc"))
  trials <- qc[qc$keep_trial, , drop = FALSE]
  if (method == "event_end") {
    # Match the original participant-by-item tertiles, with trial order breaking ties.
    trials$Pupil_tertile <- character(nrow(trials))
    groups <- split(seq_len(nrow(trials)), list(trials$subID, trials$Item), drop = TRUE)
    for (group in groups) {
      ranked <- group[order(trials$Pupil_avg[group], trials$block[group], trials$trialNum[group])]
      sizes <- rep(length(group) %/% 3L, 3L)
      sizes[seq_len(length(group) %% 3L)] <- sizes[seq_len(length(group) %% 3L)] + 1L
      trials$Pupil_tertile[ranked] <- rep(c("Low", "Medium", "High"), sizes)
    }
  }
  analysis <- join_trials(trials, behavior, "behavior")
  if (!is.null(fixation)) analysis <- join_trials(analysis, fixation, "fixation")
  write_tsv(qc, file.path(stage, "trial_qc.tsv"))
  write_tsv(analysis, file.path(stage, "analysis_trials.tsv"))
  write_tsv(do.call(rbind, lapply(results, "[[", "processing")),
            file.path(stage, "processing_summary.tsv"))
  # Publish all results with one rename after the run succeeds.
  final <- file.path(output_dir, "pipeline")
  if (!file.rename(stage, final)) stop("Could not move results to ", final, call. = FALSE)
  message("Kept ", nrow(analysis), " of ", nrow(qc), " pupil trials. ",
          sum(!analysis$behavior_matched), " kept trials lack a behavioral match.")
  invisible(analysis)
}
