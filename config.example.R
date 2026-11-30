settings <- list(
  sample_dir = "data/samples",
  behavior_csv = "data/behavioural_data.csv",
  fixation_csv = NULL, # Optional precomputed first-fixation table.
  output_dir = "results/onset",
  method = "onset", # Or "event_end" for the legacy bulk window.
  participants = NULL, # Process every sample file. To subset, use c("0001").
  blocks = NULL, # To subset, use e.g. 1:3.
  screen_size = c(2560, 1440),
  sampling_hz = NULL # Set to the verified recording rate to report window coverage.
)
