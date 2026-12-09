Compute electrode-level quality metrics to detect noisy, flat, bridged, or artifact-dominated channels before epoching and averaging. Tracking bad channels across participants also helps catch failing electrodes or worn cap leads.

## Channel Quality Metrics

| Metric | What It Measures | Diagnostic Signal |
| --- | --- | --- |
| Variance | Overall amplitude variability per channel | Very high values indicate muscle/movement artifacts; very low values indicate poor contact or a disconnected electrode |
| Kurtosis | Tailedness of the signal distribution | High values flag spiky, transient artifacts |
| Spatial correlation | Mean correlation with neighboring electrodes | Low correlation indicates local noise, poor contact, or bridging |
| Joint probability | Multi-channel statistical outlier score (`channel_joint_probability`) | Flags channels deviating from the montage-wide distribution by combining variance and correlation |

## Separating EOG-Related from Non-EOG Bad Channels

Frontal channels frequently exceed variance or joint-probability thresholds solely because of eye blinks and saccades rather than hardware faults. Computing vertical and horizontal EOG channels, detecting EOG onsets, and correlating all EEG channels against EOG (`correlation_matrix_dual_selection` with `add_zscore_columns!`) lets `partition_channels_by_eog_correlation` separate EOG-driven channels from genuinely faulty contacts before deciding whether to interpolate or reject.
