Global Field Power (GFP) and Global Dissimilarity quantify reference-independent ERP response strength and topographic dynamics across the scalp montage.

## Definitions

GFP is the spatial standard deviation across all electrodes at each time point; high GFP reflects strong, synchronised scalp potential gradients regardless of the chosen reference. Global Dissimilarity measures the rate of topographic change over time, with local peaks marking transitions between ERP components or scalp microstates.

## Functions and Options

| Function | Returns |
| --- | --- |
| `gfp` | `DataFrame` with `:time` and `:gfp` columns |
| `global_dissimilarity` | `DataFrame` with `:time` and `:dissimilarity` columns |
| `gfp_and_dissimilarity` | `DataFrame` containing `:time`, `:gfp`, and `:dissimilarity` in a single pass |

All three functions accept `channel_selection` (restrict computation to specific electrodes), `normalize` (scale values to 0–100% for cross-dataset comparison), and `condition_selection` (restrict output to specific conditions).
