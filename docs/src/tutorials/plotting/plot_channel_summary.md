# Plot Channel Summary

`channel_summary` and `plot_channel_summary` compute and plot per-channel summary statistics across time for quality control, bad-channel screening, and preprocessing verification.

## Available Metrics

`channel_summary()` computes the following statistics per channel (for all channels, specific names, pattern matches such as midline electrodes ending in `"z"`, or custom sample selections):

| Metric | Description |
|--------|-------------|
| `mean` | Average amplitude |
| `median` | Median amplitude |
| `std` | Standard deviation |
| `var` | Variance |
| `zvar` | Z-scored variance |
| `min` | Minimum value |
| `max` | Maximum value |
| `range` | Max - Min |
| `kurtosis` | Distribution tail weight |

## Plotting Options

Plot a single metric across channels as a bar plot:

```julia
EegFun.plot_channel_summary(cs, :range)
```

Compare multiple metrics in subplots:

```julia
EegFun.plot_channel_summary(cs, [:min, :max, :std, :range])
```

For epoched data, average statistics across trials before plotting:

```julia
EegFun.plot_channel_summary(cs, :range, average_over = :epoch)
```

## Interpreting Channel Metrics

Healthy scalp channels typically show comparable variance across electrodes without extreme `min`/`max` excursions. Useful diagnostic flags include:

- **Very high variance** (>2–3× median): noisy electrode, muscle/movement artifact, or loose contact; inspect for interpolation or exclusion.
- **Very low variance** (<0.5× median): flat or disconnected channel; check hardware connections.
- **Extreme min/max values**: amplifier clipping or saturation; affected segments cannot be recovered and should be excluded.

Summary plots are also useful after preprocessing to confirm reduced noise variance after filtering, near-zero channel means after baseline correction, and expected variance changes after rereferencing.


## Code Examples

::: details Show Code

```julia
# Demo: Channel Summary Plots
# Shows visualization of channel-wise summary statistics.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

# read raw data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"));
dat = EegFun.create_eegfun_data(dat);

# Some minimal preprocessing (average reference and highpass filter)
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 1)

# basic channel summary statistics
cs = EegFun.channel_summary(dat)
cs = EegFun.channel_summary(dat, channel_selection = EegFun.channels([:Fp1, :Fp2]))
cs = EegFun.channel_summary(dat, channel_selection = EegFun.channels([:Fp1, :Fp2]), sample_selection = x -> x.sample .< 2000)
cs = EegFun.channel_summary(dat, channel_selection = x -> endswith.(string.(x), "z")) # all midline channels 
cs = EegFun.channel_summary(dat, channel_selection = x -> .!(endswith.(string.(x), "z"))) # all non-midline channels 

# Plotting Channel Summaries
EegFun.plot_channel_summary(cs, :range)
EegFun.plot_channel_summary(cs, :min)
EegFun.plot_channel_summary(cs, :min, bar_color = :red)
EegFun.plot_channel_summary(cs, [:min, :max, :std, :range, :var, :zvar])
EegFun.plot_channel_summary(cs, [:range, :var])

#################################
# Epoched DataFrameEeg
#################################
# some epoched data
epoch_cfg = EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]])
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-2, 4))
cs = EegFun.channel_summary(epochs)

EegFun.plot_channel_summary(cs, :range, average_over = :epoch)
EegFun.plot_channel_summary(cs, [:min, :max, :std, :range, :var, :zvar], average_over = :epoch)

# some epoched data
epoch_cfg = [
    EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]]),
    EegFun.EpochCondition(name = "ExampleEpoch2", trigger_sequences = [[2]]),
]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-2, 4))
cs = EegFun.channel_summary(epochs)

EegFun.plot_channel_summary(cs, :range, average_over = :epoch)
EegFun.plot_channel_summary(cs, [:min, :max, :std, :range, :var, :zvar], average_over = :epoch)
```

:::

## See Also

- [API Reference](../../reference/index.md)
