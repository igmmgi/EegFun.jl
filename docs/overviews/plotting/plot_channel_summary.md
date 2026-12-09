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
