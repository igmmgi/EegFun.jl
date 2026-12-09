# Plot Topography

`plot_topography` interpolates electrode potentials across a 2D scalp projection at a single latency or averaged over a time window, supporting continuous recordings, individual epochs, and averaged ERPs (including condition difference maps and multi-panel figures).

## Interpolation Methods

| Method | Description |
| --- | --- |
| `:thin_plate` | Thin-plate spline (default; smooth surface interpolation) |
| `:nearest` | Nearest neighbor (fastest, no smoothing) |
| `:shepard` | Inverse distance weighting |
| `:multiquadratic` | Radial basis function |
| `:spherical_spline` | Spherical spline accounting for head curvature (Perrin et al., 1989) |

> **Note**: All interpolation methods except `:spherical_spline` use [ScatteredInterpolation.jl](https://github.com/eljungsk/ScatteredInterpolation.jl); `:spherical_spline` uses a custom implementation based on Perrin et al. (1989).

## Data Types and Display Options

- **Data inputs**: averages over a specified time interval for `ContinuousData`, requires an epoch index and time window for `EpochData`, and plots directly at a latency or interval for `ErpData`.
- **Surface and styling**: adjust interpolation resolution (`gridscale`), colormap, fixed `colorrange`, head outline radius, electrode markers and channel labels (visibility, font sizes, colors), and per-panel colorbar visibility, orientation, and placement.


## Code Examples

::: details Show Code

```julia
# Demo: Topographic Maps
# Shows scalp topography visualization for ERP data and components.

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

# visually selected blink like artifact via interval selection times
with_theme(Theme(colormap = :coolwarm)) do
    EegFun.plot_topography(dat, interval_selection = EegFun.times(5.973, 6.02), colorrange = (-200, 200))
end

EegFun.plot_topography(dat, interval_selection = EegFun.times(6), colorrange = (-200, 200))

# blink like artifact via sample selection predicate
EegFun.plot_topography(dat, sample_selection = x -> x.time .>= 5.973 .&& x.time .<= 6.02, colorrange = (-200, 200))

# blink like artifact across multiple time points
EegFun.plot_topography(dat, sample_selection = x -> x.time .>= 5.5 .&& x.time .<= 6.5, colorrange = (-75, 75), n_topo = 5, dims = (1, 5))
EegFun.plot_topography(
    dat,
    sample_selection = x -> x.time .>= 5.5 .&& x.time .<= 6.5,
    colorrange = (-75, 75),
    n_topo = 5,
    dims = (1, 5),
    colorbar_plot_numbers = 5,
)

# Various combinations
EegFun.plot_topography(dat, colorbar_plot = false, head_radius = 1.25)
EegFun.plot_topography(dat, gridscale = 250)
EegFun.plot_topography(dat, colormap = :inferno)
EegFun.plot_topography(dat, colormap = :redblue)
EegFun.plot_topography(dat, plot_title = "Custom Title", plot_title_fontsize = 30)
EegFun.plot_topography(dat, sample_selection = x -> x.time .>= 0.4 .&& x.time .<= 0.6)
EegFun.plot_topography(dat, sample_selection = x -> x.time .>= 0.4 .&& x.time .<= 0.6, method = :spherical_spline)
EegFun.plot_topography(dat, channel_selection = EegFun.channels([:Fp1, :Fp2, :Cz]))
EegFun.plot_topography(dat, colorbar_kwargs = (; size = 20, position = (2, 1), vertical = false))

#################################
# Epoched DataFrameEeg
#################################
# some epoched data
epoch_cfg = [
    EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]]),
    EegFun.EpochCondition(name = "ExampleEpoch2", trigger_sequences = [[2]]),
]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-2, 4))

# Separate plots
EegFun.plot_topography(epochs[1], 1) # Condition 1, Epoch 1
EegFun.plot_topography(epochs[2], 1) # Condition 2, Epoch 1
EegFun.plot_topography(epochs, colorrange = (-0.1, 0.1)) # NOTE: Consider adding aspect ratio and global scale controls in the future
EegFun.plot_topography(epochs, sample_selection = x -> x.time .>= 0.4 .&& x.time .<= 0.6)



#################################
# ERP like data
#################################
erps = EegFun.average_epochs(epochs)

EegFun.plot_topography(erps, sample_selection = x -> x.time .>= 0.4 .&& x.time .<= 0.6, colorrange = (-2, 2), time_unit = :ms)
EegFun.plot_topography(erps, interval_selection = (0.4, 0.6), colorrange = (-2, 2))

EegFun.plot_topography(erps, interval_selection = (0.4, 0.6), colorrange = (-2, 2), colorbar_plot_numbers = [1, 2])

EegFun.plot_topography(
    erps,
    interval_selection = (0.4, 0.6),
    colorrange = (-2, 2),
    colorbar_plot = true,
    colorbar_kwargs = (; position = (2, 1), vertical = false),
)

EegFun.plot_topography(erps)
EegFun.plot_topography(erps, colorrange = (-2, 2))
EegFun.plot_topography(erps[2])
EegFun.plot_topography(erps[1], gridscale = 50)
EegFun.plot_topography(erps[2], gridscale = 1000)
EegFun.plot_topography(erps[1], colormap = :inferno)
EegFun.plot_topography(erps[2], plot_title = "Custom Title", plot_title_fontsize = 30)
```

:::

## See Also

- [API Reference](../../reference/index.md)
