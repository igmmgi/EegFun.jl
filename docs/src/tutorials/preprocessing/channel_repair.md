# Channel Repair

Reconstruct noisy or poorly contacted electrodes with spatial interpolation (`repair_channels!`) using surrounding good channels, preserving a full montage for spatial analyses such as source localization.

## Interpolation Methods

- Neighbor interpolation (`method = :neighbor_interpolation`): computes a distance-weighted average of spatially adjacent electrodes. It is fast and well suited to isolated bad channels, and requires precomputed 3D neighbor relationships defined by a distance threshold.
- Spherical spline (`method = :spherical_spline`): fits spherical spline functions to model the scalp potential distribution across the head surface.

## When and How to Interpolate

Interpolate only when a small number of isolated channels show poor contact or localized noise while the rest of the montage is clean. Avoid repairing when many channels are corrupted, when bad electrodes form a contiguous spatial cluster, or when the whole recording is noisy; in those cases, rejecting the recording is safer.

Identify bad channels with channel quality metrics first, and interpolate before average re-referencing, averaging, or statistical analysis so bad electrodes do not contaminate the common average. Visually compare traces before and after repair to confirm that reconstructed channels behave consistently with their neighbors.


## Code Examples

::: details Show Code

```julia
# Demo: Channel Repair
# Shows neighbor interpolation and spherical spline for repairing bad channels.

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
EegFun.highpass_filter!(dat, 1)

EegFun.plot_databrowser(dat)

# Select a channel to repair and make this channel noisy!
channel_to_repair = :Cz
dat.data[!, channel_to_repair] .+= randn(size(dat.data[:, channel_to_repair])) * 200 # v. noisy!

# We can now see this noisy channel in the databrowser
# NB. we can actually press "R" and select Cz and apply the repair in the browser
EegFun.plot_databrowser(dat)

# Try neighbor interpolation
EegFun.repair_channels!(dat, [channel_to_repair], method = :neighbor_interpolation)

# Cz is now repaired
EegFun.plot_databrowser(dat)

# Try neighbor interpolation
EegFun.repair_channels!(dat, [channel_to_repair], method = :spherical_spline)

# Cz is now repaired
EegFun.plot_databrowser(dat)
```

:::

## See Also

- [API Reference](../../reference/index.md)
