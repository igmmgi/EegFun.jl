# Statistics

Mass-univariate ERP statistics in EegFun include parametric t-tests, cluster-based permutation testing with multiple thresholding schemes, and single-trial linear mixed models with sign-flip family-wise error rate (FWER) control.

## Core Functions

| Function | Purpose |
| --- | --- |
| `prepare_stats` | Load multi-participant ERPs for `:paired` (within-subject) or `:independent` (between-subject) designs across selected conditions, channels, and time intervals |
| `analytic_test` | Parametric t-test (uncorrected or Bonferroni-corrected) |
| `permutation_test` | Cluster-based permutation test supporting `cluster_type = :spatiotemporal` and `min_num_neighbors` spatial constraints |
| `fit_mass_lmm` | Single-trial mass-univariate linear mixed model with sign-flip FWER correction |
| `extract_predictor_stats` | Extract predictor statistics from `LmmStatsResult` for ERP and topography plotting |
| `plot_erp_stats` | Plot waveforms with significance shading and critical t-values |

## Thresholding Methods

| Method | Description |
| --- | --- |
| `:parametric` | Analytical t-distribution threshold (fastest, default) |
| `:nonparametric_common` | Single threshold from the pooled permutation distribution |
| `:nonparametric_individual` | Point-specific thresholds from each time-channel permutation distribution |

## Cluster-Based Permutation Procedure

To control the family-wise error rate across channels and time points without losing sensitivity to distributed effects:

1. Compute the test statistic at every time point × channel.
2. Group adjacent suprathreshold samples into spatiotemporal clusters.
3. Permute condition labels repeatedly (e.g., 1000 iterations) and record the maximum cluster mass on each draw.
4. Compare observed cluster masses against the permutation null distribution.


## Code Examples

::: details Show Code

```julia
# Demo: Permutation-Based Statistical Testing for ERPs
# Shows how to run permutation tests on ERP data using different
# thresholding and cluster correction approaches.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

input_dir = EegFun.example_path("data/julia/erps")
file_pattern = "erps"

println("Preparing data...")
stat_data = EegFun.prepare_stats(
    file_pattern,  # Pattern to match ERP files
    :paired;       # :paired for within-subject, :independent for between-subject
    input_dir = input_dir,
    condition_selection = EegFun.conditions([1, 2]), # Conditions to compare
    channel_selection = EegFun.channels(1:72),       # Select all 72 channels
    interval_selection = EegFun.times(),  # Full time interval
    baseline_interval = EegFun.times((-0.2, 0.0)),   # Baseline: -200 to 0 ms
    analysis_interval = EegFun.times((0.0, 1.0)),    # Analysis interval: 0-1000 ms
)

# ----------------------------------------------------------------------------
# Option: Analytic t-test with NO correction
# ----------------------------------------------------------------------------
result_analytic_no = EegFun.analytic_test(stat_data)

EegFun.plot_erp_stats(
    result_analytic_no,
    channel_selection = EegFun.channels(:PO8),
    plot_erp = true,
    plot_difference = false,
    plot_significance = true,
    plot_critical_t = true,
)

# ----------------------------------------------------------------------------
# Option: Analytic t-test with BONFERRONI correction (v. conservative; really only useful for demonstrating)
# ----------------------------------------------------------------------------
result_analytic_bonf = EegFun.analytic_test(stat_data, correction_method = :bonferroni)

EegFun.plot_erp_stats(
    result_analytic_bonf,
    channel_selection = EegFun.channels(:PO8),
    plot_erp = true,
    plot_difference = false,
    plot_significance = true,
    plot_critical_t = true,
)

# ----------------------------------------------------------------------------
# Option: Parametric Thresholding (Default, Fastest)
# ----------------------------------------------------------------------------
@time result_permutation_parametric = EegFun.permutation_test(
    stat_data,
    n_permutations = 50000,           # Number of permutations (more = more accurate)
    threshold_method = :parametric,  # Use t-distribution for thresholding
    cluster_type = :spatiotemporal,  # Cluster in space AND time
    min_num_neighbors = 3,           # Pre-filter: need 3+ neighbors
    show_progress = true,            # Show progress bar
    use_gpu = false,
)

EegFun.plot_erp_stats(
    result_permutation_parametric,
    channel_selection = EegFun.channels(:PO8),
    plot_erp = true,
    plot_difference = false,
    plot_significance = true,
    plot_critical_t = true,
)


# ----------------------------------------------------------------------------
# Option: Non-Parametric Common Thresholding
# ----------------------------------------------------------------------------
# What actually happens:
# Run ALL permutations first (collect t-matrices)
# Pool all t-values from all permutations
# Compute (1-α) percentile threshold from pooled distribution
# Use this single threshold for all points
# Reuse stored t-matrices for cluster-level inference
# Equivalent to FieldTrip: method='montecarlo', corrMethod='cluster', clusterThreshold='nonparametric_common'

@time result_permutation_nonparametric_common = EegFun.permutation_test(
    stat_data,
    n_permutations = 10000,
    threshold_method = :nonparametric_common,  # Non-parametric common threshold
    cluster_type = :spatiotemporal,
    min_num_neighbors = 3,
    show_progress = true,
    use_gpu = true,
)

# ----------------------------------------------------------------------------
# Option: Non-Parametric Individual Thresholding
# ----------------------------------------------------------------------------
# What actually happens:
# Run ALL permutations first (collect t-matrices)
# For each electrode × time point:
#    - Extract t-values from all permutations at that point
#    - Compute (1-α) percentile threshold from point-specific distribution
# Threshold observed data using point-specific thresholds
# Reuse stored t-matrices for cluster-level inference
# Equivalent to FieldTrip: method='montecarlo', corrMethod='cluster', clusterThreshold='nonparametric_individual'

@time result_permutation_nonparametric_individual = EegFun.permutation_test(
    stat_data,
    n_permutations = 10000,
    threshold_method = :nonparametric_individual,  # Non-parametric individual thresholds
    cluster_type = :spatiotemporal,
    min_num_neighbors = 3,
    show_progress = true,
    use_gpu = true,
)

# ----------------------------------------------------------------------------
# Option: Mass-Univariate Linear Mixed Models (Single-Trial EpochData)
# ----------------------------------------------------------------------------
# Requires MixedModels and StatsModels to be loaded:
using MixedModels, StatsModels

# Load your own multi-participant epoch files with:
# all_epochs = EegFun.read_all_data("/path/to/preprocessed/epochs")
# Here we generate synthetic multi-participant epochs for a self-contained demo:
all_epochs = [
    EegFun.create_synthetic_epochs(p, c, "Cond$c", 20; n_timepoints = 101, channels = [:Fz, :Cz, :Pz], sample_rate = 100) for p = 1:6
    for c = 1:2
]
lmm_results = EegFun.fit_mass_lmm(
    all_epochs,
    @formula(y ~ 1 + condition + (1 | participant));
    condition_selection = EegFun.conditions([1, 2]),
    n_permutations = 100,
    correction_method = (:cluster, :tfce), # compute multiple corrections in one pass
    neighbor_criterion = 0.4,              # optional non-mutating neighbor radius override
    # metadata = trial_df,                 # optional trial-level DataFrame (joined or row-aligned)
)
lmm_cond_stats = EegFun.extract_predictor_stats(lmm_results.cluster, 2)
EegFun.plot_erp_stats(lmm_cond_stats, channel_selection = EegFun.channels(:Pz))
EegFun.plot_stat_heatmap(lmm_results.cluster; coef = 2, sort_channels = :posterior_anterior)
```

:::

## See Also

- [API Reference](../../reference/index.md)
