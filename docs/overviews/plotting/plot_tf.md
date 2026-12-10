`plot_tf` renders time-frequency power maps from `tf_morlet`, `tf_multitaper`, or `tf_stft` as heatmaps, with support for on-the-fly baseline normalization, linear or logarithmic frequency axes, and explicit color scaling.

## Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `channel_selection` | `EegFun.channels()` | Channel predicate (e.g., `EegFun.channels(:Cz)`) |
| `baseline_interval` | `nothing` | Pre-stimulus interval for on-the-fly baseline correction |
| `baseline_method` | `:db` | `:db`, `:percent`, `:relchange`, `:absolute`, `:relative`, or `:zscore` |
| `colormap` | `:coolwarm` | Colormap for the heatmap |
| `colorrange` | auto | Explicit `(min, max)` color range |
| `yscale` | `:linear` | Frequency axis scale (`:linear` or `:log10`) |
| `colorbar_plot` | `true` | Show colorbar |
