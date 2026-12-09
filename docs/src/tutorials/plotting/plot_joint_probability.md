# Plot Joint Probability

Joint probability screening flags outlier channels by evaluating how probable each electrode's amplitude distribution is relative to the rest of the montage, catching distributional anomalies that univariate checks (variance or kurtosis alone) can miss.

## How It Works

Each channel's probability density is estimated and compared against the joint distribution across all channels. Channels whose distributions depart sharply from the rest of the array receive low joint probability scores, which can be plotted per electrode alongside variance and kurtosis metrics to document objective channel-exclusion criteria.

## Interpreting Scores and Thresholds

- **Isolated low-probability electrodes**: candidate bad channels caused by loose contact, transient pops, or local noise.
- **Uniform probabilities across channels**: consistent recording quality without clear univariate or distributional outliers.
- **Spatial clusters of low probability**: regional contact problems or localized artifacts (e.g., lateral muscle tension).

Adjust the rejection threshold based on overall recording noise, channel count (higher-density caps yield tighter distributional estimates), and how conservatively you want to flag borderline channels.


## Code Examples

::: details Show Code

```julia
# Demo: Joint Probability Plot
# Shows joint probability distributions for artifact detection.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

# read raw data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"));

# read and prepare layout file
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"));

# create EegFun data structure (EegFun.ContinuousData)
dat = EegFun.create_eegfun_data(dat, layout);

# Some minimal preprocessing (average reference and highpass filter)
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 1)

# test plot_channel_summary
jp = EegFun.channel_joint_probability(dat)
EegFun.plot_joint_probability(jp)
```

:::

## See Also

- [API Reference](../../reference/index.md)
