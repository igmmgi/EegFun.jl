Compute montage-wide descriptive statistics with `channel_summary()` to inspect recording quality across all electrodes, spot systematic biases or asymmetries, and verify the effect of preprocessing steps.

## Summary Statistics and Filtering

`channel_summary()` reports per-channel mean amplitude, variance/standard deviation, minimum and maximum values, and sample counts, which can be printed in a formatted table via `log_pretty_table()`.

Passing `sample_selection` (for example, `samples_not()` after marking extreme voltage excursions) recalculates statistics on clean segments so you can compare raw and artifact-excluded distributions side by side. Passing `channel_selection` restricts the summary to specific electrode subsets such as midline sites.
