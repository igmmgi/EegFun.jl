# Plot RSA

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


## Code Examples

::: details Show Code

```julia
# Demo: Plotting RSA Results
# Shows how to visualise Representational Similarity Analysis results:
# RDM heatmaps, dissimilarity timecourses, and model correlations.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
# LOAD DATA AND COMPUTE RSA
#######################################################################

dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout("biosemi72")
EegFun.polar_to_cartesian_xy!(layout)
dat = EegFun.create_eegfun_data(dat, layout)

EegFun.highpass_filter!(dat, 0.1)
EegFun.lowpass_filter!(dat, 30.0)

epoch_cfg = [
    EegFun.EpochCondition(name = "Cond 1", trigger_sequences = [[1]]),
    EegFun.EpochCondition(name = "Cond 2", trigger_sequences = [[2]]),
    EegFun.EpochCondition(name = "Cond 3", trigger_sequences = [[3]]),
    EegFun.EpochCondition(name = "Cond 4", trigger_sequences = [[5]]),
]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-0.25, 0.8))
EegFun.baseline!(epochs, (-0.2, 0.0))

# Compute time-resolved RSA
rsa_result = EegFun.rsa(epochs)

#######################################################################
# RDM HEATMAPS (SINGLE TIME, MULTI-TIMEPOINT GRID, & TIME-AVERAGED)
#######################################################################

# Convenience dispatcher (defaults to :rdm, or :correlations if models are attached)
EegFun.plot_rsa(rsa_result)

# Average RDM across time (default :Blues sequential colormap, diagonal top-left to bottom-right)
EegFun.plot_rdm_heatmap(rsa_result)

# RDM at a single latency (300 ms post-stimulus)
EegFun.plot_rdm_heatmap(rsa_result, time_point = 0.3)

# Multi-timepoint RDM grid with shared color scale
EegFun.plot_rdm_heatmap(rsa_result, time_point = [0.1, 0.25, 0.4, 0.55])

#######################################################################
# DISSIMILARITY TIMECOURSE
#######################################################################

# Mean off-diagonal dissimilarity ± SE across all condition pairs
EegFun.plot_rdm_timecourse(rsa_result, condition_pairs = :mean)

# All unique condition pairs (or via dispatcher: plot_rsa(rsa_result; plot_type = :timecourse))
EegFun.plot_rdm_timecourse(rsa_result, condition_pairs = :all)

# Specific condition pairs
EegFun.plot_rdm_timecourse(rsa_result, condition_pairs = [(1, 2), (1, 3), (2, 4)])

#######################################################################
# MODEL CORRELATIONS
#######################################################################

# Build theoretical model RDMs and compare against the neural RDM time series
category_model = EegFun.create_rdm([:A, :A, :B, :B]; method = :categorical)
graded_model = EegFun.create_rdm([1.0, 2.0, 3.0, 4.0]; method = :difference)

rsa_models = EegFun.compare_models(rsa_result, [category_model, graded_model]; model_names = ["Category", "Graded"], n_permutations = 100)

# Plot model correlation timecourses with significance bars
EegFun.plot_model_correlations(rsa_models)
```

:::

## See Also

- [API Reference](../../reference/index.md)
