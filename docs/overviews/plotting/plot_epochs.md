`plot_epochs` displays single-trial time-locked waveforms across channels and conditions, optionally overlaid with the trial-averaged ERP. Inspecting unaveraged epochs helps verify trigger alignment, check baseline correction, assess trial-to-trial variability, and spot outlier trials before rejection.

## Layout Modes

| Layout | Arrangement | Best For |
| --- | --- | --- |
| `:single` (default) | All selected channels overlaid on one axis | Comparing a small channel subset or overlaying conditions |
| `:grid` | One subplot per channel on a synchronized grid | Inspecting many channels simultaneously |
| `:topo` | Subplots positioned by 2D scalp coordinates (with optional scale axis) | Preserving spatial relationships across the montage |

## Styling and Interactivity

Plots support channel selection, single-trial line transparency, average-waveform line width, color palettes, custom axis limits, and grid spacing or dimension overrides.

When `interactive = true` (default), subplots share linked zoom and pan axes, keyboard shortcuts handle scaling and help, and pressing `c` opens the control panel for toggling conditions and adjusting the baseline window live.
