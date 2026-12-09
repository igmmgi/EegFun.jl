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
