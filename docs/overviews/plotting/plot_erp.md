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
