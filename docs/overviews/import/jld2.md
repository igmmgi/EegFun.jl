Save and reload EegFun data structures (`ContinuousData`, `EpochData`, `ErpData`, ICA decompositions, and statistical results) in `.jld2` format without losing types or metadata.

## Persistence Functions

| Function | Purpose |
| --- | --- |
| `save_data` | Save an `EegFunData` object (or vector) to a `.jld2` file with format metadata |
| `read_data` | Load a `.jld2` file with automatic EegFun type detection |
| `read_all_data` | Batch-load all matching `.jld2` files from a directory (with optional participant selection) |
| `group_by_condition` | Organize loaded data into an `OrderedDict` keyed by condition number |
| `batch_transform` | Apply a multi-step in-memory transform chain across matching `.jld2` files in a single read/write pass |
| `JLD2.jldsave` / `JLD2.load` | Lower-level JLD2 access for multi-key custom bundles |

## Common Usage Patterns

Save and reload single objects with `EegFun.save_data` and `EegFun.read_data` (no explicit `using JLD2` required):

```julia
EegFun.save_data("epochs.jld2", epochs)
loaded_epochs = EegFun.read_data("epochs.jld2")
```

Batch-load a cohort across participants and organize by condition for group-level analyses such as grand averaging:

```julia
all_erps = EegFun.read_all_data("./derivatives/erps/erps")
grouped = EegFun.group_by_condition(all_erps)
```

Store several related objects under named keys in one file with `JLD2.jldsave` and `JLD2.load`:

```julia
using JLD2
jldsave("results.jld2"; epochs = epochs, erps = erps, ica = ica_result)
results = load("results.jld2")    # loads everything as a Dict
```

Many EegFun plotting functions also accept `.jld2` file paths directly:

```julia
EegFun.plot_databrowser("continuous_data.jld2")
EegFun.plot_databrowser("continuous_data.jld2", "ica.jld2")
```

Keeping consistent file-naming patterns per processing stage (e.g., `erps`) allows `read_all_data` and batch analysis functions to discover participant files automatically, while avoiding holding all raw continuous recordings in memory at once. When you need to chain multiple follow-up steps (filter → re-reference → subset → resample → baseline) across all participant `.jld2` files without saving intermediate folders, use [`batch_transform`](../batch-processing.md#chaining-post-processing-steps-batch_transform):

```julia
EegFun.batch_transform("epochs"; input_dir = "./preprocessed", output_dir = "./epochs_128hz") do eps
    eps = EegFun.lowpass_filter(eps, 30.0)
    EegFun.resample!(eps, 128)
    EegFun.baseline!(eps, (-0.2, 0.0))
    return eps
end
```
