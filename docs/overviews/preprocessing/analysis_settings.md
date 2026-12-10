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
