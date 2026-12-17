Extract amplitude, latency, and area measures from participant ERPs into a `DataFrame` and CSV (wide format with one column per channel, or `:dv_channels` when `average_channels = true`), then run inferential statistics with `AnovaFun`.

## Extraction and Analysis Functions

| Function | Purpose |
| --- | --- |
| `erp_measurements` | Batch-extract amplitude, latency, or area metrics across participant ERPs to a `DataFrame` and CSV |
| `plot_erp_measurement_gui` | Interactive GUI for inspecting windows and parameters prior to batch extraction |
| `paired_ttest` | `AnovaFun` paired t-test between two conditions |
| `independent_ttest` | `AnovaFun` independent-samples t-test |
| `anova` | `AnovaFun` repeated-measures or between-subject ANOVA |
| `emmeans` / `pairwise` | `AnovaFun` estimated marginal means and pairwise follow-up contrasts |

## Measurement Types

| Category | Types |
| --- | --- |
| Amplitude | `mean_amplitude`, `max_peak_amplitude`, `min_peak_amplitude`, `peak_to_peak_amplitude` |
| Latency | `max_peak_latency`, `min_peak_latency`, `peak_to_peak_latency`, `fractional_area_latency`, `fractional_peak_latency`, `criterion_latency` |
| Area | `rectified_area`, `integral`, `positive_area`, `negative_area` |

Inspect time windows interactively with `plot_erp_measurement_gui`, run `erp_measurements` across all participant files, and pass the resulting `DataFrame` (or saved CSV) into `AnovaFun` for t-tests, multi-factor ANOVAs, and post-hoc contrasts.
