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
