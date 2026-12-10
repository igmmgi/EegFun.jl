# Plot ERP Measurements

`EegFun.plot_erp_measurements` overlays quantified ERP measurements directly onto condition waveforms, shading the analysis interval and marking the extracted values (mean amplitude, peak amplitude, or peak latency). It accepts in-memory ERP objects as well as JLD2 file paths directly.

## Parameters

| Parameter | Purpose |
| --- | --- |
| `analysis_interval` | Time window for measurement (seconds) |
| `baseline_interval` | Baseline correction window |
| `channel_selection` | Channels to plot |
| `condition_selection` | Conditions to include |
| `layout` | `:single` (default), `:grid`, `:topo`, or `PlotLayout` |

The examples below cover mean-amplitude overlays, peak-latency markers on selected channels, multi-channel grid layouts, and plotting directly from saved JLD2 files.


## Code Examples

::: details Show Code

```julia
# Demo: Plotting ERPs with Measurement Overlays
# Computes and visualizes ERP measurements in a single call.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

dat = EegFun.read_data(EegFun.example_path("data/julia/erps/example1_erps.jld2"))

# Mean amplitude
# EegFun.plot_erp_measurements(dat, "mean_amplitude", analysis_interval = (0.3, 0.5), baseline_interval = (-0.2, 0.0)) # not really useful as too crowded!

# Peak latency with specific channels
EegFun.plot_erp_measurements(
    dat,
    "max_peak_latency",
    analysis_interval = (0.0, 1.0),
    baseline_interval = (-0.2, 0.0),
    channel_selection = EegFun.channels([:Cz, :Pz]),
)

# Grid layout
EegFun.plot_erp_measurements(dat, "max_peak_amplitude", analysis_interval = (0.0, 1.0), baseline_interval = (-0.2, 0.0), layout = :grid)

# Load from file path
EegFun.plot_erp_measurements(
    EegFun.example_path("data/julia/erps/example1_erps.jld2"),
    "max_peak_amplitude",
    analysis_interval = (0.0, 1.0),
    baseline_interval = (-0.2, 0.0),
    condition_selection = EegFun.conditions([1]),
    channel_selection = EegFun.channels([:Cz, :Pz]),
    average_channels = true,
)
```

:::

## See Also

- [API Reference](../../reference/index.md)
