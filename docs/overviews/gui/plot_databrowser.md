`plot_databrowser` opens an interactive viewer for scrolling through continuous recordings and epoched trials, inspecting preprocessing overlays, repairing noisy channels, and capturing selections for downstream analysis.

## Navigation and Overlays

Scroll or drag to pan through time, zoom to inspect short segments, click channels to select them, or drag across the canvas to mark time intervals. For epoched datasets, step directly between individual trials.

The browser renders trigger markers alongside diagnostic columns added during preprocessing, including extreme-value flags (`is_extreme_value!()`), epoch extraction boundaries (`mark_epoch_intervals!()`), and interactive channel repair via spherical spline or neighbor interpolation.

## ICA Integration

Pass an ICA decomposition alongside the data to inspect component time courses and toggle artifact components live:

```julia
EegFun.plot_databrowser(dat, ica_result)
```

## Capturing Analysis Settings

Selections made in the browser (time regions, channel subsets, and sample masks) are returned in `analysis_settings` and can be applied programmatically:

```julia
res = EegFun.plot_databrowser(dat)
dat_new = EegFun.apply_analysis_settings(dat, res.analysis_settings)
```

## Keyboard Shortcuts

| Key | Action |
|-----|--------|
| `I` | Show help/info |
| `R` | Open channel repair menu |
| `C` | Clear current selections |
| `Arrow keys` | Navigate time intervals |

## Styling and Direct File Loading

Trace appearance and selection highlights can be overridden via keyword arguments:

```julia
EegFun.plot_databrowser(dat,
    channel_line_width = 2,
    selection_color = :red,
    selection_alpha = 0.5,
)
```

Saved JLD2 files can also be passed directly without loading them first:

```julia
EegFun.plot_databrowser("dat.jld2")                   # saved continuous data
EegFun.plot_databrowser("epochs.jld2", "ica.jld2")    # saved epochs and ica result
```
