# Automated Batch Processing

EegFun.jl provides automated pipelines that process an entire cohort of EEG recordings from raw data to cleaned epochs. You provide a TOML configuration file; the pipeline handles file discovery, preprocessing, artifact management, and cohort-level reporting.

## Running a Pipeline

```julia
using EegFun

# Run the pipeline
EegFun.preprocess("config.toml")

```

Relative paths in the TOML file are resolved relative to the config file's directory, so you can keep the config alongside your analysis script.

## TOML Configuration

A pipeline config must specify **input files**, **output settings**, and **preprocessing parameters**. You only need to include values that differ from the defaults; EegFun fills in the remaining defaults automatically. You can generate a starter config with `EegFun.generate_config_template()`.

### Minimal Example

```toml
[files.input]
directory = "./raw_data"
raw_data_files = "\\.bdf"          # regex pattern matching raw files
layout_file = "biosemi64.csv"
epoch_condition_file = "epochs.toml"

[files.output]
directory = "./preprocessed_files"

[preprocess]
epoch_start = -0.2
epoch_end = 0.8
reference_channel = "avg"
```

### Key Configuration Sections

| Section | Controls |
| --- | --- |
| `[files.input]` | Raw data directory, file pattern, layout file, epoch condition file |
| `[files.output]` | Output directory, which intermediate files to save (epochs, ERPs, ICA) |
| `[preprocess]` | Epoch interval, reference channel |
| `[preprocess.eeg]` | Artifact thresholds (absolute μV and z-score) |
| `[preprocess.eog]` | EOG channel definitions and detection criteria |
| `[preprocess.filter.highpass]` | High-pass filter (cutoff, order, method) |
| `[preprocess.filter.lowpass]` | Low-pass filter (cutoff, order, method) |
| `[preprocess.filter.ica_highpass]` | Separate high-pass for the ICA copy (typically 1 Hz) |
| `[preprocess.filter.ica_lowpass]` | Optional low-pass for the ICA copy |
| `[preprocess.ica]` | Whether to apply ICA, percentage of data to use |
| `[preprocess.layout]` | Neighbor distance criterion for channel repair |

> [!TIP]
> Run `EegFun.generate_config_template(filename = "config.toml")` to write a fully commented template with all available options and their defaults.

### Epoch Condition File

The epoch condition file is a separate TOML that defines which trigger sequences form each experimental condition:

```toml
[epochs]

[[epochs.conditions]]
name = "standard"
trigger_sequences = [[1]]
reference_index = 1

[[epochs.conditions]]
name = "deviant"
trigger_sequences = [[2]]
reference_index = 1

# Multi-trigger sequence with timing constraint
[[epochs.conditions]]
name = "response_locked"
trigger_sequences = [[1, 100], [2, 100]]
reference_index = 2
timing_pairs = [[1, 2]]
min_interval = 0.1
max_interval = 1.5
```

## Processing Lifecycle

### Phase 1: Setup

- Loads and validates the TOML configuration
- Reads the electrode layout and computes spatial neighbors
- Discovers raw data files matching the file pattern
- Parses epoch condition definitions

### Phase 2: Continuous Processing (per file)

- Filtering: high-pass to remove drift, optional low-pass
- EOG and artifact detection: computes EOG channels, marks extreme values, and flags bad channels via channel joint probability and z-score variance
- Channel repair: interpolates bad scalp channels using neighbor weights
- Rereferencing: standardizes electrode voltages (e.g. average reference)
- ICA: optionally runs ICA on a separately filtered copy of the data, identifies artifact components (eye blinks, muscle, line noise), and removes them from the original

### Phase 3: Epoching and Cleanup

- Epoch extraction: cuts the continuous data around triggers
- Baseline correction: subtracts the pre-stimulus mean
- Per-epoch artifact detection: flags epochs exceeding amplitude thresholds
- Per-epoch repair: interpolates channels that are only bad in specific epochs
- Epoch rejection: removes epochs that cannot be repaired

### Phase 4: Cohort Consolidation

After all files are processed:

- Epoch count summary: how many trials survived per participant and condition
- Channel reliability: which electrodes were frequently repaired
- ICA statistics: average components removed per participant

## Logging and Error Isolation

Each run writes structured log files so preprocessing decisions can be reviewed after the fact.

If a single file fails (corrupt data, missing triggers, etc.), the pipeline logs the error and continues with the remaining files. Output logs include:

- A study-level log summarizing the entire cohort run and aggregate statistics.
- Per-file logs recording warnings, decisions, and per-participant metrics:
  - Number and percentage of trials removed and remaining per condition.
  - Number of ICA components identified and removed.
  - Channels that were repaired or interpolated.
- Traceability metadata recording the pipeline version and configuration used.

## Output Files

The pipeline saves intermediate and final outputs as JLD2 files (controlled by `[files.output]` flags):

| File suffix | Contents |
| --- | --- |
| `_continuous_raw` | Raw continuous data after import |
| `_continuous_corrected` | Continuous data after filtering, ICA, and repair |
| `_epochs_raw` | Epochs before ICA and artifact rejection |
| `_epochs_corrected` | Epochs after ICA and per-epoch channel repair (before rejection) |
| `_epochs` | Final cleaned epochs after rejection |
| `_erps_raw` / `_erps_corrected` / `_erps` | Averaged ERPs at each corresponding stage |
| `_ica` | ICA decomposition results |
| `_artifact_info` | Artifact tracking (repaired channels, rejected epochs, ICA components) |

## Custom Pipelines

If the built-in pipeline does not match your workflow, generate a starter script with config loading, logging, and error handling already wired up:

```julia
EegFun.generate_pipeline_template("my_pipeline.jl", "my_preprocess")
```

Edit the processing steps inside `my_pipeline.jl`, then run it like the default pipeline:

```julia
include("my_pipeline.jl")
my_preprocess("config.toml")
```

## Post-Processing

### Quality-Control Report

Generate an HTML report and summary CSV from the pipeline output directory (load `CairoMakie` or `GLMakie` to include plots):

```julia
using EegFun, CairoMakie

EegFun.pipeline_report("preprocessed_files")
```

This writes `pipeline_report.html` and `pipeline_qc_summary.csv` in `"preprocessed_files"`. Optional `[files.output]` saves add sections when present: `_ica` adds removed component topographies, `_epochs` computes single-trial Welch PSDs (falling back to `_erps`), and `_erps_raw` (or `_epochs_raw`) adds pre- vs. post-cleaning overlays.

`pipeline_qc_summary.csv` stores numeric epoch, per-condition, channel-repair, and ICA counts for participant filtering:

```julia
using CSV, DataFrames
qc = CSV.read("preprocessed_files/pipeline_qc_summary.csv", DataFrame)
```

Key options: `low_epoch_threshold = 70.0`, `max_ica_pct = 15.0`, `save_csv = true`, and `include_plots = true` (see the [API Reference](../reference/analysis.md)).

### Excluding High-Artifact Files

Use `subset_bad_data` to move participants below a retention threshold to an `"excluded"` subdirectory:

```julia
EegFun.subset_bad_data("preprocessed_files", 70.0)
```

### Chaining Post-Processing Steps (`batch_transform`)

After `preprocess()` saves cleaned `.jld2` files (such as `*_epochs.jld2`), you often want to run several follow-up steps across all participants (for example, low-pass filtering, re-referencing, dropping non-scalp channels, downsampling for mass-univariate LMMs, and baseline correction).

Calling individual batch functions one by one (`lowpass_filter(...)`, then `rereference(...)`, then `resample(...)`, …) writes a full intermediate folder to disk after every step. For high-sampling-rate epochs across a cohort, that produces tens of gigabytes of throwaway copies.

`EegFun.batch_transform` avoids intermediate copies by loading **one participant file at a time**, running your chain of normal in-memory EegFun calls, and saving the final result once:

#### Minimal Example

Put the steps you would run on a single participant's `data` inside a `do data ... end` block (Julia's syntax for passing an anonymous function as the first argument) and **return** the result at the end:

```julia
EegFun.batch_transform(
    "erps";
    input_dir = "./preprocessed_files",
    output_dir = "./erps_30hz",
) do erps
    erps = EegFun.lowpass_filter(erps, 30.0)
    EegFun.baseline!(erps, (-0.2, 0.0))
    return erps
end
```

*(You can also pass a regular named function instead of a `do`-block: `EegFun.batch_transform(my_steps, "erps"; input_dir = ..., output_dir = ...)`.)*

#### Multi-Step Chain with Automatic Caching

```julia
res = EegFun.batch_transform(
    "epochs";
    input_dir = "./preprocessed_files",
    output_dir = "./epochs_128hz",
    participant_selection = EegFun.participants_not([33]),
    overwrite = false,  # default: skip files already in output_dir
) do eps
    eps = EegFun.lowpass_filter(eps, 30.0)
    EegFun.rereference!(eps, [:M1, :M2])
    eps = EegFun.subset(eps; channel_selection = EegFun.channels_not([:M1, :M2, :hEOG, :vEOG]))
    EegFun.resample!(eps, 128)
    EegFun.baseline!(eps, (-0.2, 0.0))
    return eps
end
# First run:  (success = 47, skipped = 0, errors = 0)
# Re-run:     (success = 0, skipped = 47, errors = 0)
```

#### Behavior Notes

- **Return value:** Your function receives whatever `read_data` loads from each `.jld2` file (typically `Vector{EpochData}` or `Vector{ErpData}`) and must return an `EegFunData` or vector of `EegFunData`. Returning `nothing` is logged in `res.errors` and writes nothing.
- **Caching (`overwrite = false`):** By default, existing outputs in `output_dir` are skipped *before* reading the input file, so re-running an analysis script only processes newly added participants. Pass `overwrite = true` to rebuild existing outputs.
- **Options:** Use `participant_selection` or `condition_selection` to filter inputs, `filename_modifier = f -> replace(f, "_epochs" => "_epochs_128hz")` to rename outputs, or `parallel = true` (with `julia -t auto`) to process participants concurrently. A log file (`batch_transform.log`) is saved inside `output_dir`.

## Preprocessing Approach

The pipeline follows a minimal-intervention approach to preprocessing. Guided by the principle that excessive cleaning can distort the signal (Delorme, 2023), we sit slightly above "EEG is better left alone": clear artifacts are removed and ICA is enabled by default for standard artifact components, focusing on:

- Conservative filtering: a gentle high-pass to remove drift, with optional low-pass
- Targeted ICA: primarily removing clear eye blinks, saccades, and line/channel noise
- Repair over rejection: interpolating isolated bad channels preserves trial counts
- Moderate epoch thresholds: rejecting clearly contaminated epochs without aggressive pruning

Several processing steps draw on the statistical thresholding approach described in FASTER (Nolan, Whelan, & Reilly, 2010), and the practical workflow has been influenced by Dudschig, Mackenzie, Strozyk, Kaup, & Leuthold (2016).

**References:**

- Delorme, A. (2023). EEG is better left alone. *Scientific Reports*, 13(1), 2372.
- Nolan, H., Whelan, R., & Reilly, R. B. (2010). FASTER: Fully automated statistical thresholding for EEG artifact rejection. *Journal of Neuroscience Methods*, 192(1), 152–162.
- Dudschig, C., Mackenzie, I. G., Strozyk, J., Kaup, B., & Leuthold, H. (2016). The sounds of sentences: Differentiating the influence of physical sound, sound imagery, and linguistically implied sounds on physical sound processing. *Cognitive, Affective, & Behavioral Neuroscience*, 16(5), 940–961.

## Next Steps

- [Manual Preprocessing](manual-preprocessing.md): rationale behind each pipeline stage
- [Artifact Handling](artifact-handling.md): interactive review and fine-grained artifact control
- [Epoch Selection](epoch-selection.md): trigger patterns and TOML condition files
- [Selection Patterns](selection-patterns.md): channel, sample, and time filters used in config and scripts
