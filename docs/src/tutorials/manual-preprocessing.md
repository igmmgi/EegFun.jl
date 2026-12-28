# Manual Preprocessing

While `EegFun.jl` provides the automated `preprocess()` pipeline for batch processing, you may want to run each preprocessing stage manually for exploration, custom workflows, or teaching. This guide explains the order and rationale behind each step.

> [!TIP]
> See the [preprocessing_workflow demo](../tutorials/workflows/preprocessing_workflow.md) for a runnable end-to-end script.
> The automated equivalent is documented in [Batch Processing](batch-processing.md).

## Approach

EEG preprocessing trades off noise removal against signal preservation:

- Too lenient artifact rejection leaves contaminated trials in your ERPs.
- Over-aggressive filtering or ICA removes brain activity along with noise.

The sequence below matches the defaults used in `EegFun.preprocess`.

## Step-by-Step Guide

### 1. Load Data and Configure Layout

```julia
EegFun.polar_to_cartesian_xy!(layout)
EegFun.polar_to_cartesian_xyz!(layout)
EegFun.get_neighbors_xy!(layout, 0.4)
dat = EegFun.create_eegfun_data(raw_data, layout)
```

- **2D coordinates** are used for topographic plots.
- **3D coordinates** are used for spherical spline interpolation.
- **Neighbors** are precomputed for neighbor-based channel repair and spatial clustering.

Adjust the neighbor distance to your electrode density (distance is in normalized units where `1.0` is the scalp equator; higher-density 128-channel caps typically use a smaller radius around `0.3`).

### 2. Mark Epoch Windows

```julia
EegFun.mark_epoch_intervals!(dat, epoch_cfg, [-0.2, 1.0])
```

Adds a boolean `:epoch_interval` column so artifact detection and EOG correlation focus on task epochs rather than inter-trial breaks. Skip this step for resting-state recordings where the entire recording is analyzed.

### 3. Rereference Before Filtering

```julia
EegFun.rereference!(dat, :avg)
```

Rereferencing before filtering prevents artifacts on a noisy reference channel from spreading into all channels during filtering. This is the order used by `EegFun.preprocess`.

Common references:

- `:avg`: Average reference (typical for dense arrays of 64+ channels)
- `:Cz`: Single-channel reference (common for sparse arrays with <32 channels)
- `[:M1, :M2]`: Linked mastoids (common in auditory and language ERP studies)

### 4. Apply Initial Filters

```julia
EegFun.highpass_filter!(dat, 0.1)  # Remove DC drift (e.g., BioSemi BDF)
EegFun.lowpass_filter!(dat, 30.0)  # Remove higher-frequency noise
```

- **High-pass (0.1 Hz)** removes DC offsets and slow drift while keeping slow ERP components intact.
- **Low-pass (30 Hz)** attenuates high-frequency muscle noise and 50/60 Hz line noise.

| Study Type | High-pass | Low-pass | Rationale |
|:---|:---:|:---:|:---|
| Standard ERPs | 0.1 Hz | 30 Hz | Preserve slow components (P300, N400, etc.) |
| ICA training copy | 1.0 Hz | 40 Hz | Stationarity improves ICA decomposition |
| Gamma analysis | 0.5 Hz | 100 Hz | Retain high-frequency activity |
| Infants/Children | 0.3 Hz | 20 Hz | More conservative passband |

> [!WARNING]
> Avoid high-pass filtering above 0.5 Hz for standard ERP analyses, as higher cutoffs can distort slow components such as the P300.

### 5. Calculate EOG Channels

```julia
# vEOG = mean(Fp1, Fp2) - mean(IO1, IO2)
EegFun.channel_difference!(dat,
    channel_selection1 = EegFun.channels([:Fp1, :Fp2]),
    channel_selection2 = EegFun.channels([:IO1, :IO2]),
    channel_out = :vEOG,
)
```

Bipolar `vEOG` (blinks / vertical eye movements) and `hEOG` (horizontal saccades) channels are used to flag eye-contaminated channels and identify ocular ICA components. If your cap has no dedicated EOG electrodes, `Fp1 - IO1` (or `Fp1` alone) and `F7 - F8` (or `F9 - F10`) are common substitutes.

### 6. Extract Uncorrected Epochs (Optional)

```julia
epochs_uncorrected = EegFun.extract_epochs(dat, epoch_cfg, (-0.2, 1.0))
```

Extracting an uncorrected copy before ICA and rejection lets you compare raw vs. cleaned ERPs and verify that cleaning did not distort the signal. Skip if disk space or memory is tight.

### 7. Detect Artifacts in Continuous Data

```julia
# Extreme artifacts (exclude from ICA training)
EegFun.is_extreme_value!(dat, 250.0, channel_out = :is_extreme_value_250)

# Moderate artifacts (used later for epoch rejection)
EegFun.is_extreme_value!(dat, 75.0, channel_out = :is_artifact_value_75)
```

Using two thresholds keeps saturated or gross movement artifacts (>250 μV) out of ICA training without discarding normal blinks before ICA has a chance to separate them.

### 8. Identify Bad Channels

```julia
summary = EegFun.channel_summary(dat, sample_selection = EegFun.samples(:epoch_interval))
cjp = EegFun.channel_joint_probability(dat, sample_selection = EegFun.samples(:epoch_interval))
bad_channels = EegFun.identify_bad_channels(summary, cjp)
```

Bad channels stand out by unusually high variance (noisy), near-zero variance (flat/broken), extreme kurtosis (spiky), or low joint probability. Identifying them now allows you to exclude them from ICA training (Step 9) and interpolate them cleanly afterward (Step 10), preserving the rank of the ICA input.

### 9. Run ICA on Clean Good Channels

```julia
dat_ica = EegFun.subset(dat, channel_selection = EegFun.channels_not(bad_channels))
EegFun.highpass_filter!(dat_ica, 1.0)
ica_result = EegFun.run_ica(dat_ica, sample_selection = EegFun.samples_not(:is_extreme_value_250))
```

- **1 Hz high-pass** on the temporary ICA copy improves stationarity without distorting the 0.1 Hz-filtered main dataset.
- **Excluding bad channels** prevents noisy or interpolated channels from reducing rank or dominating components.
- ICA can be skipped on very clean recordings with minimal eye movement or low-density caps (<32 channels).

After fitting ICA, identify and subtract artifactual components (e.g., via `identify_components` and `subtract_ica_components!`) on `dat`.

### 10. Repair Bad Channels

```julia
EegFun.repair_channels!(dat, bad_channels, method = :neighbor_interpolation)
```

Interpolating bad channels *after* ICA ensures they are reconstructed from ICA-cleaned neighboring electrodes rather than contaminating the ICA unmixing matrix.

Available methods:

- `:neighbor_interpolation`: Distance-weighted average of neighboring channels (fast, 2D or 3D)
- `:spherical_spline`: Spherical spline interpolation (requires 3D coordinates)

### 11. Recalculate EOG After ICA

```julia
EegFun.channel_difference!(dat, ...)  # Recalculate vEOG and hEOG
```

Because subtracting ICA components modifies the scalp channels, recompute bipolar `vEOG` and `hEOG` so they reflect the cleaned data.

### 12. Extract Epochs from Cleaned Data

```julia
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-0.2, 1.0))
```

### 13. Baseline Correction

```julia
EegFun.baseline!(epochs, (-0.2, 0.0))  # Pre-stimulus baseline (or omit interval for full epoch)
```

Removing per-trial DC offsets before epoch-level artifact detection prevents baseline shifts from tripping amplitude thresholds.

### 14. Two-Stage Epoch Repair and Rejection

```julia
# Stage 1: Detect bad epochs
rejection_info_step1 = EegFun.detect_bad_epochs_automatic(epochs, abs_criterion = 75.0)

# Stage 2: Repair isolated bad channels within epochs
EegFun.repair_artifacts!(epochs, rejection_info_step1)

# Stage 3: Re-detect remaining artifacts after repair
rejection_info_step2 = EegFun.detect_bad_epochs_automatic(epochs, abs_criterion = 75.0)

# Stage 4: Reject remaining bad epochs
epochs_clean = EegFun.reject_epochs(epochs, rejection_info_step2)
```

Epochs contaminated on only one or two channels can often be rescued via per-epoch interpolation instead of discarding the entire trial, keeping trial counts higher while rejecting broadly contaminated epochs.

## Common Pitfalls

- **Over-filtering ERPs:** Keep high-pass cutoffs around 0.1 Hz for ERP waveforms; apply 1 Hz high-pass only to the temporary ICA training copy.
- **Skipping EOG recalculation:** Recompute `vEOG`/`hEOG` after ICA subtraction so downstream checks see the cleaned signal.
- **Losing too many trials:** If retention drops sharply (typical minimums vary by component, from ~20–30 trials for large components like P300 to 100+ for smaller early potentials), inspect whether a single bad channel or an overly strict threshold is driving rejections.

## Decision Flow

```mermaid
graph TD
    A[Load Data] --> B{High-density array?}
    B -->|Yes >64 ch| C[Average Reference]
    B -->|No <32 ch| D[Cz Reference]
    C --> E[Filter: 0.1 Hz highpass, 30 Hz lowpass]
    D --> E
    E --> F{Clean data?}
    F -->|Yes| G[Skip ICA]
    F -->|No| H[Run ICA with 1 Hz highpass]
    H --> I[Remove artifact components]
    I --> J[Repair bad channels]
    G --> K[Extract epochs]
    J --> K
    K --> L[Baseline correct]
    L --> M[Two-stage rejection with repair]
    M --> N[Average to ERPs]
```

## Summary

| Step | When to Customize | Key Parameter |
|:---|:---|:---|
| Rereference | Sparse arrays, auditory studies | `:avg` vs `:Cz` vs `[:M1, :M2]` |
| High-pass | ICA vs ERP analysis | 0.1 Hz (ERP), 1.0 Hz (ICA) |
| Low-pass | Gamma vs ERP analysis | 30 Hz (ERP), 100 Hz (gamma) |
| Artifact threshold | Clean vs noisy recordings | 75 μV (typical), 50–150 μV range |
| ICA | Very clean data or <32 ch | Skip if no eye artifacts |
| Baseline | Stimulation timing | Pre-stimulus window vs full epoch |

## Further Reading

- [Artifact Handling](artifact-handling.md): detecting and repairing bad channels and epochs
- [Batch Processing](batch-processing.md): running `preprocess` across a full cohort
- [Selection Patterns](selection-patterns.md): channel, sample, and epoch filters used throughout preprocessing
- [Preprocessing Workflow demo](../tutorials/workflows/preprocessing_workflow.md): runnable script version of this guide
