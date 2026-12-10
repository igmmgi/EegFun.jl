# Plot Time-Frequency

`plot_tf` renders time-frequency power maps from `tf_morlet`, `tf_multitaper`, or `tf_stft` as heatmaps, with support for on-the-fly baseline normalization, linear or logarithmic frequency axes, and explicit color scaling.

## Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `channel_selection` | `EegFun.channels()` | Channel predicate (e.g., `EegFun.channels(:Cz)`) |
| `baseline_interval` | `nothing` | Pre-stimulus interval for on-the-fly baseline correction |
| `baseline_method` | `:db` | `:db`, `:percent`, `:relchange`, `:absolute`, `:relative`, or `:zscore` |
| `colormap` | `:coolwarm` | Colormap for the heatmap |
| `colorrange` | auto | Explicit `(min, max)` color range |
| `yscale` | `:linear` | Frequency axis scale (`:linear` or `:log10`) |
| `colorbar_plot` | `true` | Show colorbar |


## Code Examples

::: details Show Code

```julia
# Demo: Plotting Time-Frequency Data
# Shows how to plot time-frequency decomposition results as heatmaps,
# with options for baseline correction, colour maps, and log-scaled axes.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
# LOAD DATA AND RUN TF DECOMPOSITION
#######################################################################

dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout("biosemi72")
EegFun.polar_to_cartesian_xy!(layout)
dat = EegFun.create_eegfun_data(dat, layout)

EegFun.highpass_filter!(dat, 0.5)
EegFun.lowpass_filter!(dat, 100.0)

epoch_cfg = EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]])
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-0.5, 1.0))  # -500 to 1000 ms

EegFun.baseline!(epochs, (-0.2, 0.0))

# Morlet wavelet decomposition
tf_data = EegFun.tf_morlet(epochs, frequencies = 2:2:60)

#######################################################################
# BASIC TIME-FREQUENCY PLOT
#######################################################################

# plot first available channel
EegFun.plot_tf(tf_data)

#######################################################################
# SPECIFIC CHANNEL
#######################################################################

EegFun.plot_tf(tf_data, channel_selection = EegFun.channels(:Cz))

#######################################################################
# WITH BASELINE CORRECTION
#######################################################################

# apply dB baseline 
EegFun.plot_tf(tf_data, channel_selection = EegFun.channels(:Cz), baseline_interval = (-0.3, 0.0), baseline_method = :db)

# percentage change baseline
EegFun.plot_tf(tf_data, channel_selection = EegFun.channels(:Cz), baseline_interval = (-0.3, 0.0), baseline_method = :percent)

#######################################################################
# LOG-SCALED FREQUENCY AXIS
#######################################################################

EegFun.plot_tf(tf_data, channel_selection = EegFun.channels(:Cz), baseline_interval = (-0.3, 0.0), yscale = :log10)

#######################################################################
# CUSTOM COLOUR MAP AND RANGE
#######################################################################

EegFun.plot_tf(
    tf_data,
    channel_selection = EegFun.channels(:Cz),
    baseline_interval = (-0.3, 0.0),
    colormap = :RdBu,
    colorrange = (-15.0, 15.0),
)
```

:::

## See Also

- [API Reference](../../reference/index.md)
