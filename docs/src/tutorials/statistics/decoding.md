# Decoding

Time-resolved multivariate pattern analysis (MVPA) trains a classifier across all scalp channels at each time point to test when distributed spatial patterns distinguish between experimental conditions.

## Pipeline

Prepare epoched data across participants for selected conditions and time intervals:

```julia
participant_epochs = EegFun.prepare_decoding(
    "epochs",
    condition_selection = EegFun.conditions([1, 2]),
    interval_selection = (-0.2, 1.5),
)
```

Run k-fold cross-validated SVM classification at each time point (splitting trials into `n_folds` folds, training on `k - 1` folds, testing on the held-out fold, and averaging across folds and `n_iterations` repetitions):

```julia
all_decoded = EegFun.decode_libsvm(
    participant_epochs,
    n_iterations = 5,
    n_folds = 3
)
```

Compute the group grand average, test decoding accuracy against chance (50% for two-class decoding), and plot the time course with significance markers:

```julia
grand_avg = EegFun.grand_average(all_decoded)
stats = EegFun.test_against_chance(all_decoded, alpha = 0.05)
stats_cluster = EegFun.test_against_chance_cluster(all_decoded, alpha = 0.05)
EegFun.plot_decoding(grand_avg, stats)
```

## Multiple Comparison Correction

| Function / Option | Description |
|-------------------|-------------|
| `test_against_chance(..., correction_method = :none)` | Uncorrected point-wise tests (liberal) |
| `test_against_chance(..., correction_method = :bonferroni)` | Divides `alpha` by the number of time points (very conservative for dense time series) |
| `test_against_chance_cluster(...)` | Cluster-based permutation testing over contiguous time intervals, controlling family-wise error rate |

Interpret only time intervals that survive multiple-comparison correction (such as cluster-based permutation testing via `test_against_chance_cluster`) and report corrected p-values alongside cluster extents.

## Data and Cross-Validation Settings

- **Class balance and trial counts**: equalize trial counts across conditions (`equalize_trials = true`) so chance accuracy stays unbiased, aim for at least 30–50 clean trials per condition, and reject artifacts before decoding.
- **Cross-validation parameters**: `n_folds` typically ranges from 3 to 10 (fewer folds when trial counts are low), and `n_iterations` from 5 to 20 to stabilize accuracy estimates at the cost of extra runtime.

The examples below validate the pipeline on synthetic data with controllable SNR before applying it to real multi-participant EEG data and comparing correction methods.


## Code Examples

::: details Show Code

```julia
# Demo: Multivariate Pattern Analysis (MVPA) / Decoding
# Shows time-resolved classification using LIBSVM, with synthetic data creation,
# grand averaging, and statistical testing (uncorrected, Bonferroni, cluster-based).

using EegFun
using GLMakie
using DataFrames
using Random

@info EegFun.section("MVPA/DECODING MANUAL TEST")

# Create synthetic data for 10 participants
# Adjustable difficulty via signal_strength and noise_level
difficulty = "hard"

if difficulty == "easy" # maybe a bit extreme! :-)
    signal_strength, noise_level = 2.0, 0.1
elseif difficulty == "medium"
    signal_strength, noise_level = 1.0, 0.3
else  # hard
    signal_strength, noise_level = 0.25, 0.75
end

println("  Using difficulty: $difficulty (signal=$signal_strength, noise=$noise_level)")
all_synthetic = [
    [
        EegFun.create_synthetic_epochs(p, 1, "Cond1", 100; signal_strength = signal_strength, noise_level = noise_level),
        EegFun.create_synthetic_epochs(p, 2, "Cond2", 100; signal_strength = signal_strength, noise_level = noise_level),
    ] for p = 1:10
]
EegFun.plot_epochs(all_synthetic[1]) # VP1
EegFun.plot_epochs(all_synthetic[2]) # VP2
EegFun.plot_epochs(all_synthetic[3]) # VP3
# and so on

# Decode synthetic data (batch method)
decoded_synthetic = EegFun.decode_libsvm(all_synthetic; n_iterations = 20, n_folds = 3)
grand_avg_synthetic = EegFun.grand_average(decoded_synthetic)

EegFun.plot_decoding(decoded_synthetic)    # every "VP"
EegFun.plot_decoding(grand_avg_synthetic)  # grand average

# Test and plot with different methods
stats_none = EegFun.test_against_chance(decoded_synthetic, alpha = 0.05, correction_method = :none)
EegFun.plot_decoding(grand_avg_synthetic, stats_none, plot_title = "Synthetic Data: No Correction")

stats_bonf = EegFun.test_against_chance(decoded_synthetic, alpha = 0.05, correction_method = :bonferroni)
EegFun.plot_decoding(grand_avg_synthetic, stats_bonf, plot_title = "Synthetic Data: Bonferroni")

stats_cluster = EegFun.test_against_chance_cluster(decoded_synthetic, alpha = 0.05)
EegFun.plot_decoding(grand_avg_synthetic, stats_cluster, plot_title = "Synthetic Data: Cluster-based")
```

:::

## See Also

- [API Reference](../../reference/index.md)
