`plot_gfp` plots Global Field Power (GFP), the spatial standard deviation across electrodes at each time point, alongside optional butterfly ERP traces and Global Dissimilarity (which quantifies topographic change between consecutive time points). Because GFP is polarity-independent and reference-free, its peaks mark moments of strong scalp field activity without selecting a single electrode.

## Plotting Methods

| Call | Output | Use Case |
| --- | --- | --- |
| `plot_gfp(erp)` | Single-condition GFP trace | Quick inspection |
| `plot_gfp([erp1, erp2])` | Overlaid multi-condition GFP | Condition comparisons |
| `plot_gfp(gfp_dataframe)` | Pre-computed GFP `DataFrame` | Custom analysis pipelines |

## Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `normalize` | `true` | Percentage scaling (`true`) or raw μV (`false`) |
| `show_erp_traces` | `false` | Add overlaid ERP waveforms |
| `show_dissimilarity` | `false` | Add Global Dissimilarity panel |
| `channel_selection` | `channels()` | Channel subset for GFP calculation |
