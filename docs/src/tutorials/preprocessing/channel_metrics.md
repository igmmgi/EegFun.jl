# Channel Metrics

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


## Code Examples

::: details Show Code

```julia
# Demo: Channel Metrics
# Shows how to compute and visualize channel-wise metrics (variance, kurtosis, etc.).

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

# read raw data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"));

# read and prepare layout file
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"));
EegFun.polar_to_cartesian_xy!(layout)

dat = EegFun.create_eegfun_data(dat, layout)

# minimal preprocessing
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 0.1)

# extreme value bool column
EegFun.is_extreme_value!(dat, 100)

# channel joint probability
channel_joint_probability = EegFun.channel_joint_probability(dat)
channel_joint_probability = EegFun.channel_joint_probability(dat, sample_selection = EegFun.samples_not(:is_extreme_value_100))

# Calculate EOG signals
EegFun.channel_difference!(
    dat,
    channel_selection1 = EegFun.channels([:Fp1, :Fp2]),
    channel_selection2 = EegFun.channels([:IO1, :IO2]),
    channel_out = :vEOG,
); # vertical EOG = mean(Fp1, Fp2) - mean(IO1, I02)
EegFun.channel_difference!(
    dat,
    channel_selection1 = EegFun.channels([:F9]),
    channel_selection2 = EegFun.channels([:F10]),
    channel_out = :hEOG,
); # horizontal EOG = F9 - F10

EegFun.detect_eog_onsets!(dat, 50, :vEOG, :is_vEOG)
EegFun.detect_eog_onsets!(dat, 30, :hEOG, :is_hEOG)


# Calculate correlations between all channels and EOG channels
cm = EegFun.correlation_matrix_dual_selection(
    dat,
    sample_selection = EegFun.samples(),  # All samples
    channel_selection1 = EegFun.channels(),  # All EEG channels
    channel_selection2 = EegFun.channels([:vEOG, :hEOG]),  # EOG channels
)
EegFun.add_zscore_columns!(cm)

bad_channels = [:Fp1, :AF3]
non_eog_related, eog_related = EegFun.partition_channels_by_eog_correlation(bad_channels, cm)
```

:::

## See Also

- [API Reference](../../reference/index.md)
