# Plot Correlation Heatmap

Channel-to-channel Pearson correlation heatmaps and sensor-layout overlays diagnose bad electrodes, salt-bridge artifacts, reference effects, and EOG spread across the scalp.

## Computing and Plotting Correlations

Compute the full channel-by-channel correlation matrix and inspect it as a symmetric heatmap (diagonal = 1.0, off-diagonals colored from low to high correlation):

```julia
cm = EegFun.correlation_matrix(dat)
EegFun.plot_correlation_heatmap(cm)
```

Restrict the matrix to a specific electrode subset:

```julia
cm = EegFun.correlation_matrix(dat, channel_selection = EegFun.channels([:Fp1, :Fp2, :C3, :C4]))
```

To assess eye-movement contamination across the scalp, correlate two separate channel sets (rows = EEG channels, columns = EOG channels):

```julia
cm = EegFun.correlation_matrix_dual_selection(
    dat,
    channel_selection1 = EegFun.channels(),              # All EEG
    channel_selection2 = EegFun.channels([:vEOG, :hEOG]) # EOG
)
```

Correlations can also be overlaid directly on the 2D sensor layout relative to a selected reference electrode, showing spatial falloff across the scalp.

## Interpreting Spatial Patterns

In clean recordings, adjacent electrodes correlate strongly (~0.7–0.9) due to volume conduction, with correlation decreasing smoothly with distance. Departures indicate specific issues:

- **Low correlation across all neighbors (<0.3)**: appears as a distinct low-correlation row and column; indicates a noisy or loose channel to interpolate or exclude.
- **Near-perfect correlation between adjacent electrodes (>0.99)**: indicates electrical bridging (e.g., excess gel connecting neighboring sensors), which generally requires attention during electrode setup.
- **High EEG–EOG correlation**: expected at frontal poles (`Fp1`, `Fp2`), and helpful for checking whether ocular activity propagates further posteriorly before applying ICA.


## Code Examples

::: details Show Code

```julia
# Demo: Correlation Heatmap
# Shows correlation matrices between channels or trials.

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

# create EegFun data structure (EegFun.ContinuousData)
dat = EegFun.create_eegfun_data(dat, layout);

# Some minimal preprocessing (average reference and highpass filter)
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 1)

# Correlation Matrix
cm = EegFun.correlation_matrix(dat)
EegFun.plot_correlation_heatmap(cm, plot_title = "Full Correlation Matrix")

cm = EegFun.correlation_matrix(dat, channel_selection = EegFun.channels([:Fp1, :Fp2, :C3, :C4]))
EegFun.plot_correlation_heatmap(cm, plot_title = "Selected Correlations")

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

# Calculate correlations between all channels and EOG channels
cm_eog = EegFun.correlation_matrix_dual_selection(
    dat,
    sample_selection = EegFun.samples(),  # All samples
    channel_selection1 = EegFun.channels(),  # All EEG channels
    channel_selection2 = EegFun.channels([:vEOG, :hEOG]),  # EOG channels
)

# Visualize which EEG channels are correlated with EOG
EegFun.plot_correlation_heatmap(cm_eog, plot_title = "EEG-EOG Correlations", xlabel = "EOG Channels", ylabel = "EEG Channels")

# Display channel correlations in layout
cm = EegFun.correlation_matrix(dat)
EegFun.plot_layout_2d(layout, correlation_matrix = cm)
```

:::

## See Also

- [API Reference](../../reference/index.md)
