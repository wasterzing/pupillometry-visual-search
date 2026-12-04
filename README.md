# Preparatory pupil dynamics and the timing of visual search

How does pupil size before a search relate to how quickly someone finds the target and responds? We measure pupil change during the delay, then split reaction time at the first fixation on the target.

```text
Delay onset           Search onset            First target fixation          Response
     |---- pupil change ---->|---- target acquisition ---->|---- post-fixation ---->|
                             |-------------------- total RT ---------------------->|
```

This repository grew out of Wyatt Sterzing's Harvey pupil project. The workflow starts with the raw EyeLink sample reports and produces a trial table you can use for the participant-level and multilevel models.

![Pupil-change coefficients for the five multilevel timing models](examples/figures/04-multilevel-effects.png)

The figure comes from the simulated demo. Error bars on the coefficient plots show the estimate ± 1.96 standard errors (an approximate 95% interval). An asterisk marks a singular fit.

## Run the pipeline

Install these two R packages before running the pipeline. PupilPre cleans the gaze and pupil samples, and VWPre builds the event time series.

```r
install.packages(c("PupilPre", "VWPre"))
```

Make a copy of `config.example.R` at `data/config.R` and point it at your input files. Run the command below from the repository root so relative paths resolve from there. On Windows, write paths with forward slashes in the R config.

```sh
Rscript run_pipeline.R data/config.R
```

For a test run, set `participants` and `blocks` to a small subset. Leave both as `NULL` to run every matching export. Give each run a new or empty `output_dir`.

## Inputs

| Setting | Format |
| --- | --- |
| `sample_dir` | One EyeLink Data Viewer **sample report** per participant and block, named `sample_delay_participant_<ID>_<block>.xls`. These reports are UTF-16LE tab-delimited text. The runner also accepts `.tsv` and `.txt` extensions for the same format. |
| `behavior_csv` | Trial-level behavioral CSV, such as `behavioural_data.csv`. Include `subID`, `block`, and `trialNum`. Other fields, such as `RT`, `correct`, and `fixBreak`, are carried through. |
| `fixation_csv` | Optional precomputed trial-level first-fixation CSV, such as `sum_fix_df_HMM.csv`, with the same three key columns. Leave this setting as `NULL` to omit fixation measures. |

Use the EyeLink sample export layout that includes `RECORDING_SESSION_LABEL`, `TRIAL_INDEX`, `TIMESTAMP`, `EYE_TRACKED`, the gaze, pupil, blink, and motion fields used by PupilPre, plus the study columns `targCat` and `trialNum`. The onset method also needs the `SAMPLE_MESSAGE` field carrying `DELAY_ONSET` and `SEARCH_ONSET`. The fixation-level EyeLink export `eyetracking_data.csv` sits upstream of the optional precomputed fixation summary.

The script reads the participant ID and block from the sample filename and ignores leading zeros in numeric IDs. Check that each participant–block–trial combination appears only once per input table. The joined table keeps pupil trials that pass QC and flags missing behavioral or fixation matches. If two inputs use the same column name, the incoming column gets a `behavior_` or `fixation_` prefix.

## Pupil measures

Both methods use the right eye and keep the original settings for off-screen samples, blinks, and artifacts. The default screen size is 2560 × 1440 pixels. You can inspect the full cleaned time series in the sample output, including samples outside the analysis windows.

| Method | Window and exclusion rule | Measures |
| --- | --- | --- |
| `onset` (default) | First 200 ms from the delay onset and final 200 ms before the search onset. Each window requires at least 70% valid samples. Missing onset markers or empty windows fail QC. | Early mean, late mean, and late minus early pupil size. |
| `event_end` | Final 300 ms relative to the last recorded time of the event, including the endpoint. At least 50% of samples must be valid. | Mean pupil size and tertiles within participant and item over the selected blocks. |

The valid-sample percentage is based on the rows actually recorded in each window. Set `sampling_hz` to the recording rate to see how those counts compare with the expected number of samples. Use the coverage columns to spot windows with too few or too many rows. Trial inclusion follows the validity rules in the table. Note the method and sample rate when reporting results.

## Outputs

Look for the `pipeline/` folder inside `output_dir` when processing finishes.

| Output | Contents |
| --- | --- |
| `samples/*_cleaned.tsv` | Cleaned sample data for each recording block. |
| `logs/` | PupilPre blink and artifact cleanup logs. |
| `processing_summary.tsv` | Per-block sample counts, trial counts, and percentages missing at each cleaning stage. |
| `trial_qc.tsv` | Window measurements and pass flags for all observed pupil events. |
| `analysis_trials.tsv` | QC-passing pupil trials with behavioral fields and optional fixation fields. |

Keep local configuration, participant data, and generated results in the ignored `data/` and `results/` directories.

## Behavioral performance and tonic pupil state

Once the onset pipeline finishes, pass its trial table to `run_analysis.R`. This step follows the analyses in `behavAnalysis.R` and `persistanceAnalysis.R`.

```sh
Rscript run_analysis.R results/onset/pipeline/analysis_trials.tsv results/behavior
```

- **Continuous pupil and reaction time.** Fit separate models per participant for within-block standardized late pupil size and late-minus-early pupil change. The change model includes a block fixed effect when multiple blocks contribute. RT models use correct trials without early responses, late responses, or fixation breaks.
- **Tonic pupil state and behavioral performance.** Classify each QC-passing, behavior-matched trial as at or above its block mean late pupil size, or below it. Fit separate participant-level models for RT, accuracy, and, when available, first fixation on the target and first fixation in the high-probability zone. The tonic-state models include a block fixed effect when multiple blocks contribute. Binary-outcome coefficients are on the log-odds scale.

The analysis writes `analysis/model_coefficients.tsv` with trial counts and fit status, and `analysis/tonic_state_summary.tsv` with descriptive means and counts by participant, block, and state. Each binary outcome uses trials where that outcome is recorded. Single-block analyses omit the block term. The above/below-mean definition is the tonic state available in the original persistence script.

## Multilevel reaction time and target acquisition

Install `lmerTest` for this step. Use the onset-method output produced with a fixation CSV containing `first_fix_on_target_start`. Both `RT` and `first_fix_on_target_start` are expected in seconds. Pass the same full behavioral CSV used for preprocessing so the history calculation includes trials that failed pupil QC.

```r
install.packages("lmerTest")
```

```sh
Rscript run_multilevel.R results/onset/pipeline/analysis_trials.tsv data/behavioural_data.csv results/mixed_models
```

The five timing models follow `pupil_multilevel_analysis.R`. Each uses pupil change standardized within participant and block. The models ask whether pupil change relates to overall response speed, how long it takes to find the target, or how long it takes to respond once the target is fixated. One model compares the two stages directly, and another checks whether the total-RT result holds after accounting for previous-trial RT. The three stage models use the same trials and require a target fixation after search onset and before the response.

Models use maximum likelihood, with fixed effects for target probability, item category, trial order, block, and prior-trial target probability. Random intercepts account for participant and participant-specific block. Prior-trial covariates require consecutive trial numbers within the same block. The multilevel RT eligibility follows the original script, which requires a correct response, a recorded RT, no late response, no fixation break, and at least 70% valid samples in each window.

| Timing model | Outcome |
| --- | --- |
| Total RT | Search onset to response |
| Target acquisition | Search onset to first fixation on the target |
| Post-fixation | First fixation on the target to response |
| Stage difference | Target acquisition time minus post-fixation time |
| Previous-RT adjustment | Total RT, with an additional covariate for preceding-trial RT |

When the fixation summary includes `first_ia_on_target`, the runner also fits a **multilevel logistic model of attentional selection** with the same pupil predictor, covariates, and random intercepts. It estimates whether the first fixation landed on the target. This model includes trials with recorded first-fixation outcomes and excludes fixation breaks. It does not impose a correct-response or recorded-RT criterion.

Participant-level RT models standardize pupil predictors after applying their RT filters and exclude early responses. The original multilevel work standardizes on all pupil-QC-passing trials before applying the RT filter, which excludes late responses and fixation breaks. Tonic pupil-state classification uses the QC-passing, behavior-matched trials within a block. These distinctions are retained to reproduce each analysis's trial definition.

Results include `multilevel/fixed_effects.tsv` with singular-fit and convergence diagnostics, `multilevel/trial_counts.tsv`, `multilevel/models.rds`, and `multilevel/linear_residuals.rds`. The original trial-order transformation is `(trialNum - 30.5) / 20`. Supply a center and a positive scale as the final two command arguments to change it. Participant and block selection comes from preprocessing.

## Figures and exploratory summaries

```sh
Rscript run_figures.R results/onset/pipeline results/behavior/analysis results/mixed_models/multilevel data/behavioural_data.csv results/figures
```

The [synthetic example figures](examples/figures/) use simulated trials from eight synthetic participants. They illustrate window QC, participant-level RT and tonic-state coefficients, multilevel timing and attentional-selection coefficients, binned residual diagnostics, and exploratory trial-history summaries. The plotted effects are properties of the simulation. Models retain the original millisecond scale to keep the intervals and their difference interpretable. The residual plots help assess whether a transformed RT sensitivity model is warranted.

Exploratory outputs include within-block correlations from overlapping trailing 10-trial windows and mean current pupil size by accuracy and validity one and two trials back. History is drawn from the full behavioral trial sequence. Windows do not cross blocks or skip trial numbers. Overlapping windows are descriptive and do not provide independent observations. The four-participant slope t-test and alternative cluster-length analyses are omitted.

## Synthetic example

```sh
Rscript run_demo.R results/demo
```

To try the models and plots without participant data, run this demo. It uses a fixed seed to generate behavioral data and a trial table that has already passed QC, then runs both modeling stages and recreates the example plots. You'll need `lmerTest`.
