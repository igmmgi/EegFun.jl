# Plot ERP

`plot_erp` renders condition-averaged ERP waveforms in single-axis, grid, or topographic layouts, and composes with `plot_topography!` for figures with scalp-map insets.

## Layout Modes

| Layout | Description |
|--------|-------------|
| `:single` | One axis with overlaid conditions or channels |
| `:grid` | Multiple subplots, one per channel |
| `:topo` | Subplots arranged by 2D scalp coordinates |

## Single Layout

Average across selected channels:

```julia
EegFun.plot_erp(erps, average_channels = true)
```

Overlay individual channels with color-coding:

```julia
EegFun.plot_erp(erps, average_channels = false, colormap = :viridis)
```

Restrict to a channel subset:

```julia
EegFun.plot_erp(erps,
    channel_selection = EegFun.channels([:Cz, :PO7, :PO8]),
    average_channels = false
)
```

## Grid Layout

Plot each channel in its own subplot:

```julia
EegFun.plot_erp(erps, layout = :grid)
```

Control grid dimensions, skipped cells, and subplot gaps via `layout_kwargs`:

```julia
EegFun.plot_erp(erps,
    channel_selection = EegFun.channels([:F3, :Cz, :PO7, :PO8, :Fp1, :Fp2]),
    layout = :grid,
    layout_kwargs = (; grid_dims = (3, 2))  # 3 rows × 2 columns
)
```

```julia
EegFun.plot_erp(erps,
    layout = :grid,
    layout_kwargs = (; grid_dims = (3, 4), grid_skip_positions = [(2, 1), (2, 3)])  # Leave empty
)
```

```julia
EegFun.plot_erp(erps,
    layout = :grid,
    layout_kwargs = (; grid_rowgap = 0, grid_colgap = 0)
)
```

## Topographic Layout

Arrange channel axes according to their scalp coordinates:

```julia
EegFun.plot_erp(erps, layout = :topo)
```

## Polarity, Legends, and Padding

Plot negative voltage upward (standard ERP convention):

```julia
EegFun.plot_erp(erps, yreversed = true)  # Negative up
```

Configure legend channel anchors, legend columns, and outer figure padding:

```julia
EegFun.plot_erp(erps,
    legend_channel = [:Fp1, :M2],  # Channels for legend
    legend_nbanks = 3              # Number of legend columns
)
```

```julia
EegFun.plot_erp(erps,
    figure_padding = (150, 150, 150, 150)  # left, right, bottom, top
)
```

## Combining ERP Waveforms with Topography Insets

Use the mutating `plot_erp!` and `plot_topography!` methods to place a scalp topography inset onto a Makie figure:

```julia
using GLMakie
fig = Figure(size = (800, 800))
ax1 = Axis(fig[1, 1])
ax2 = Axis(fig[1, 1], width = Relative(0.2), height = Relative(0.2))

EegFun.plot_erp!(fig, ax1, erps, average_channels = true)
EegFun.plot_topography!(fig, ax2, erps[1],
    point_plot = false,
    label_plot = false,
    colorbar_plot = true
)
```

Caller-configured `Axis` styling (such as font sizes, custom labels, titles, grids, and limits) is preserved by `plot_erp!`, `plot_erp_errorbar!`, `plot_stat_heatmap!`, and `plot_topography!` unless explicitly overridden via keyword arguments. You can also pass arbitrary per-channel values (`Vector`, `Dict`, or wide/long `DataFrame`) directly with a `Layout` to `plot_topography` or `plot_topography!`:

```julia
EegFun.plot_topography(channel_scores, layout; colorrange = (-1.0, 1.0), clip_to_head = true)
```


## Code Examples

::: details Show Code

```julia
# Demo: ERP Plotting
# Shows ERP waveform visualization with various customization options.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

# read raw data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"));

# read and prepare layout file
layout = EegFun.read_layout("biosemi72");
EegFun.polar_to_cartesian_xy!(layout)

# create EegFun data structure (EegFun.ContinuousData)
dat = EegFun.create_eegfun_data(dat, layout);

# Some minimal preprocessing (average reference and highpass filter)
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 0.1)

# EPOCHS -> ERPs
epoch_cfg = [
    EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]]),
    EegFun.EpochCondition(name = "ExampleEpoch2", trigger_sequences = [[2]]),
]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-2, 4))
erps = EegFun.average_epochs(epochs)

EegFun.plot_erp(erps, layout = :single)
EegFun.plot_erp(erps, layout = :grid)
EegFun.plot_erp(erps[1], layout = :topo)


with_theme(Theme(colormap = :coolwarm)) do
    EegFun.plot_erp(
        erps,
        layout = :grid,
        channel_selection = EegFun.channels([:Fp1, :M2]),
        legend_channel = [:Fp1, :M2],
        yreversed = true,
        theme_fontsize = 30,
    )
end

with_theme(theme_dark()) do
    EegFun.plot_erp(erps, layout = :grid, legend_channel = [:Fp1, :M2], yreversed = true)
end

EegFun.plot_erp(
    erps,
    channel_selection = EegFun.channels([:F3, :Cz, :PO7, :PO8, :Fp1, :Fp2]),
    layout = :grid,
    layout_kwargs = (; grid_dims = (3, 2), grid_skip_positions = [(2, 1)]),
)

EegFun.plot_erp(
    erps,
    channel_selection = EegFun.channels([:Cz, :PO7, :PO8, :Fp1, :Fp2, :F3]),
    layout = :grid,
    layout_kwargs = (; grid_dims = (2, 3)),
    axis_type = :origin,
    scale_x_value = 0.5,
    scale_y_value = 5.0,
    xlabel = "s",
    ylabel = "μV",
)



EegFun.plot_erp(
    erps,
    channel_selection = EegFun.channels([:Cz, :PO7, :PO8, :Fp1, :Fp2, :F3, :T8, :F4]),
    layout = :grid,
    layout_kwargs = (; grid_dims = (3, 4), grid_skip_positions = [(2, 1), (2, 3)]),
)

EegFun.plot_erp(
    erps,
    channel_selection = EegFun.channels([:Cz, :PO7, :PO8, :Fp1, :Fp2, :F3]),
    layout = :grid,
    layout_kwargs = (; grid_dims = (2, 4), grid_skip_positions = [(2, 1), (2, 3)], grid_rowgap = 0, grid_colgap = 0),
    figure_padding = (150, 150, 150, 150),
)

# ERP Plots (:single)
EegFun.plot_erp(erps, average_channels = false, colormap = :viridis, legend_nbanks = 12)
EegFun.plot_erp(erps[1], average_channels = false, colormap = :viridis, legend_nbanks = 12)

EegFun.plot_erp(erps, average_channels = true)
EegFun.plot_erp(erps, channel_selection = EegFun.channels([:Cz, :PO7, :PO8]), average_channels = true)
EegFun.plot_erp(erps, channel_selection = EegFun.channels([:Cz, :PO7, :PO8]), average_channels = false)
EegFun.plot_erp(erps, channel_selection = EegFun.channels([:Cz, :PO7, :PO8]), average_channels = false, legend_nbanks = 3)
EegFun.plot_erp([erps[1], erps[1]], channel_selection = EegFun.channels([:PO8]))

# ERP Plots (:grid)
EegFun.plot_erp(erps, layout = :grid)
EegFun.plot_erp(erps, channel_selection = EegFun.channels([:Cz, :PO7, :PO8, :Fp1, :Fp2, :F3]), layout = :grid)

# EPR Plots (:topo)
EegFun.plot_erp(erps, layout = :topo)
EegFun.plot_erp([erps[1], erps[1]], layout = :topo)
EegFun.plot_erp(erps, layout = :topo, channel_selection = EegFun.channels([:Fp1, :Fp2, :PO8]))

# Combined plots
using GLMakie
fig = Figure(size = (800, 800))
ax1 = Axis(fig[1, 1])
ax2 = Axis(fig[1, 1], width = Relative(0.2), height = Relative(0.2), halign = 0, valign = 0)
EegFun.plot_erp!(fig, ax1, erps, average_channels = true)
EegFun.plot_topography!(
    fig,
    ax2,
    erps[1];
    point_plot = false,
    label_plot = false,
    colorbar_plot = true,
    colorbar_position = (1, 1),
    colorbar_kwargs = (;
        width = Relative(0.03),
        height = Relative(0.2),
        tellheight = false,
        tellwidth = false,
        halign = 0.25,
        valign = 0,
        flipaxis = true,
    ),
)
fig

GLMakie.closeall()
```

:::

## See Also

- [API Reference](../../reference/index.md)
