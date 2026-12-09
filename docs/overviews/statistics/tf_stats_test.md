Group-level time-frequency statistics follow the same pipeline as ERP statistics: batch wavelet decomposition, multi-participant data assembly with frequency/time selection and baseline correction, analytic or spatiotemporal cluster-permutation testing, and contour or topographic significance plots.

## Core Functions

| Function | Purpose |
| --- | --- |
| `tf_morlet` | Batch Morlet wavelet decomposition from saved epoch files |
| `prepare_stats` | Load multi-participant TF data for paired or independent comparisons with frequency, time, and baseline selection |
| `analytic_test` | Parametric t-test (fast exploratory check without permutations) |
| `permutation_test` | Spatiotemporal cluster-based permutation test across channels, frequencies, and time |
| `plot_tf` | Single-channel TF power heatmap with baseline correction |
| `plot_tf_stats` | Per-channel TF heatmap with significance contours |
| `plot_topography` | Scalp map averaged over a frequency band and time window |
| `plot_topography_stats` | Band-specific scalp map with significance highlighting |
