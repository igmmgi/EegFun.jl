# Analysis Settings

Store and replay preprocessing parameters across recordings with `AnalysisSettings`, either to standardise a pipeline across participants or to reproduce settings chosen interactively in the databrowser GUI.

## Tracked Parameters

An `AnalysisSettings` object records the preprocessing recipe:

| Field | Contents |
| --- | --- |
| `hp_filter` | High-pass filter cutoff frequency |
| `lp_filter` | Low-pass filter cutoff frequency |
| `reference` | Re-referencing scheme (e.g., `:avg`, `:Cz`, `:custom`) |
| `reference_channels` | Specific channel symbols when using a custom reference |
| `repaired_channels` | Channels scheduled for interpolation |
| `repair_method` | Spatial interpolation method |
| `removed_ica_components` | ICA component indices to subtract |
| `selected_regions` | Selected time intervals in seconds (`Vector{Tuple{Float64,Float64}}`) |

## Applying Settings and Provenance Tracking

Apply a saved recipe with `apply_analysis_settings!(dat, settings)` (in-place), `apply_analysis_settings(dat, settings)` (returns a processed copy), or `apply_analysis_settings!(dat, ica, settings)` when ICA component removal is included.

Every EegFun data object also maintains an `analysis_info` record that logs applied filters, reference changes, and other preprocessing steps automatically.


## Code Examples

::: details Show Code

```julia
# Demo: Analysis Settings
# Shows how to save and replay preprocessing settings
# (filter, rereference, ICA) using AnalysisSettings.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
# SETUP
#######################################################################

dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout("biosemi72")
EegFun.polar_to_cartesian_xy!(layout)
dat = EegFun.create_eegfun_data(dat, layout)


#######################################################################
# INSPECTING ANALYSIS INFO
#######################################################################

# Every EegFun data object tracks its preprocessing state
dat.analysis_info  # shows reference, filter info

# Apply some preprocessing
EegFun.highpass_filter!(dat, 0.1)
EegFun.rereference!(dat, :avg)

# Check that analysis info is updated
dat.analysis_info  # now shows hp_filter = 0.1, reference = :avg


#######################################################################
# USING ANALYSIS SETTINGS
#######################################################################

# AnalysisSettings stores a recipe for preprocessing
settings = EegFun.AnalysisSettings(hp_filter = 1.0, lp_filter = 30.0, reference = :avg)

# Apply settings to fresh data (non-mutating — returns a processed copy)
dat_fresh = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
dat_fresh = EegFun.create_eegfun_data(dat_fresh, layout)

dat_processed = EegFun.apply_analysis_settings(dat_fresh, settings)
dat_processed.analysis_info

# Or apply in-place (mutating)
# EegFun.apply_analysis_settings!(dat_fresh, settings)
```

:::

## See Also

- [API Reference](../../reference/index.md)
