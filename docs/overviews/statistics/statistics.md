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
