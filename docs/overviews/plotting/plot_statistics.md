`EegFun.plot_erp_stats` overlays ERP statistical test results onto condition waveforms, supporting difference waves, t-statistic traces, critical-t thresholds, and significance bars for both analytic t-tests and cluster-based permutation tests.

## Plotting Methods

| Call | Purpose |
| --- | --- |
| `EegFun.plot_erp_stats(result, channel_selection=EegFun.channels(:Cz))` | Plot analytic test results |
| `EegFun.plot_erp_stats(perm_result, channel_selection=EegFun.channels(:Cz))` | Plot permutation test results |

## Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `layout` | `:single` | Layout: `:single`, `:grid`, or `:topo` |
| `channel_selection` | `EegFun.channels()` | Channel predicate (e.g., `EegFun.channels(:Cz)`) |
| `plot_erp` | `true` | Show condition ERP waveforms |
| `plot_se` | `false` | Show ± SE shading around ERP waveforms |
| `plot_difference` | `false` | Show difference wave (A − B) |
| `plot_tvalues` | `false` | Overlay t-statistic curve |
| `plot_significance` | `false` | Add significance bars |
| `plot_critical_t` | `false` | Show critical t-value lines |
| `difference_offset` | `0.0` | Vertical offset for difference wave (μV) |
| `significance_position` | `:auto` | `:auto`, `:bottom`, `:zero`, or a `Float64` |
| `significance_color` | `(:gray, 0.6)` | Color for significance bars |
