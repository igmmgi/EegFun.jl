# Plot ERP Image

`plot_erp_image` renders single-trial EEG epochs as a 2D heatmap (time on the x-axis, trials on the y-axis, amplitude encoded by color) with the averaged ERP plotted above it by default. Unlike averaged ERP waveforms alone, ERP images expose latency jitter, trial-to-trial amplitude fluctuations, slow drift across the session, and outlier trials containing artifacts.

## Layout Options

| Layout | Description |
|--------|-------------|
| `:single` | All selected channels stacked in one column |
| `:grid` | Channels arranged in a grid |
| `:topo` | Channels positioned by 2D scalp coordinates |

## Display Options

Smooth trial-to-trial noise with a moving boxcar average across neighboring trials:

```julia
EegFun.plot_erp_image(epochs, boxcar_average = 20)
```

Adjust color limits or hide the colorbar:

```julia
EegFun.plot_erp_image(epochs, colorbar_plot = false)  # Hide colorbar
EegFun.plot_erp_image(epochs, colorrange = (-50, 50))  # Custom range
```

Suppress the averaged ERP trace above the heatmap:

```julia
EegFun.plot_erp_image(epochs, plot_erp = false)  # Hide the averaged ERP
```

## Reading ERP Images

- **Vertical bands**: activity with consistent latency and phase across trials (time- and phase-locked evoked responses).
- **Tilted or jittered bands**: latency variability across trials, which smears out the averaged ERP.
- **Gradual horizontal or vertical shifts**: sustained potentials or slow baseline drift over the recording.
- **Bright or dark horizontal streaks**: single-trial artifacts such as blinks, movement, or transient electrode pops.
- **Uniform speckle**: high-frequency noise or non-phase-locked (induced) activity.


## Code Examples

::: details Show Code

```julia
# Demo: ERP Image Plots
# Shows trial-by-trial ERP activity as image/heatmap plots.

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

# EPOCHS
epoch_cfg = EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]])
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-2, 4))

EegFun.plot_erp_image(epochs, layout = :single)  # average of all channels
EegFun.plot_erp_image(epochs, layout = :single, channel_selection = EegFun.channels([:PO7, :PO8]))
EegFun.plot_erp_image(epochs, layout = :single, channel_selection = EegFun.channels([:PO7, :PO8]), interpolate = true)

EegFun.plot_erp_image(epochs, layout = :grid, colorbar_plot = false)
EegFun.plot_erp_image(epochs, layout = :grid, colorbar_plot = true)

EegFun.plot_erp_image(epochs, layout = :topo)
EegFun.plot_erp_image(epochs, channel_selection = EegFun.channels([:PO7]))
EegFun.plot_erp_image(epochs, channel_selection = EegFun.channels([:Fp1]), plot_erp = false)


EegFun.plot_erp_image(epochs, layout = :single)

EegFun.plot_erp_image(
    epochs,
    channel_selection = EegFun.channels([:PO7, :PO8]),
    layout = :single,
    boxcar_average = 2,
    colorrange = (-50, 50),
)

EegFun.plot_erp_image(epochs, layout = :topo, boxcar_average = 20, colorrange = (-50, 50))
```

:::

## See Also

- [API Reference](../../reference/index.md)
