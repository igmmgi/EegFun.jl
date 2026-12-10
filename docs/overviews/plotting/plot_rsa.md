Representational Similarity Analysis (RSA) plotting functions inspect pairwise neural dissimilarity matrices (RDMs), track how dissimilarity between condition pairs evolves over time, and compare observed neural RDMs against theoretical model RDMs.

## Plotting Functions

| Function | Purpose |
| --- | --- |
| `plot_rsa(rsa_result; plot_type = :auto)` | Convenience dispatcher (`:rdm`, `:timecourse`, `:correlations`, or `:auto` — selects `:correlations` if model correlations are present, otherwise `:rdm`) |
| `plot_rdm_heatmap(rsa_result)` | Display an RDM as a heatmap at one time point, a vector of time points (multi-panel grid with shared color scale), or averaged across time |
| `plot_rdm_timecourse(rsa_result)` | Plot pairwise dissimilarity over time (individual pairs or mean ± SE across all off-diagonal pairs) |
| `plot_model_correlations(rsa_result)` | Plot neural-to-model RDM correlations over time with optional noise ceiling band and contiguous significance bars |

## Parameters

| Parameter | Function | Description |
| --- | --- | --- |
| `time_point` | `plot_rdm_heatmap` | Single latency (seconds), vector of latencies for a multi-panel grid (e.g. `[0.1, 0.25, 0.4]`), or `nothing` to average across time |
| `colormap` | `plot_rdm_heatmap` | Colormap for the heatmap (default `:Blues`) |
| `colorrange` | `plot_rdm_heatmap` | Explicit `(min, max)` color scale limits (`nothing` for auto) |
| `colorbar_plot` | `plot_rdm_heatmap` | Show or hide colorbar (default `true`) |
| `yreversed` | `plot_rdm_heatmap` | Reverse y-axis so the zero diagonal runs top-left to bottom-right (default `true`) |
| `annotate` | `plot_rdm_heatmap` | Annotate cells with numeric values (`:auto` annotates when ≤ 10 conditions, or `true`/`false`) |
| `condition_pairs` | `plot_rdm_timecourse` | Pairs to plot: `:all` / `:upper` (unique pairs), `:mean` (mean off-diagonal dissimilarity ± SE), or explicit vector of `(i, j)` tuples |
| `colors` | `plot_rdm_timecourse`, `plot_model_correlations` | Custom line colors (defaults to Makie's Wong colorblind-safe palette) |
| `error_alpha` | `plot_rdm_timecourse` | Opacity of the ± SE ribbon when `condition_pairs = :mean` |
| `show_significance`, `alpha` | `plot_model_correlations` | Highlight significant time intervals (default `true`, `alpha = 0.05`) |
| `significance_position`, `sig_alpha` | `plot_model_correlations` | Placement (`:bottom`, `:top`, or `Float64`) and opacity of horizontal significance bars |
