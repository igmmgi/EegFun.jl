Save and reload EegFun data structures (`ContinuousData`, `EpochData`, `ErpData`, ICA decompositions, and statistical results) in `.jld2` format without losing types or metadata.

## Persistence Functions

| Function | Purpose |
| --- | --- |
| `save_data` | Save an `EegFunData` object (or vector) to a `.jld2` file with format metadata |
| `read_data` | Load a `.jld2` file with automatic EegFun type detection |
| `read_all_data` | Batch-load all matching `.jld2` files from a directory (with optional participant selection) |
| `group_by_condition` | Organise loaded data into an `OrderedDict` keyed by condition number |
| `JLD2.jldsave` / `JLD2.load` | Lower-level JLD2 access for multi-key custom bundles |

## Common Usage Patterns

Save and reload single objects with `EegFun.save_data` and `EegFun.read_data` (no explicit `using JLD2` required):

```julia
EegFun.save_data("epochs.jld2", epochs)
loaded_epochs = EegFun.read_data("epochs.jld2")
```

Batch-load a cohort across participants and organise by condition for group-level analyses such as grand averaging:

```julia
all_erps = EegFun.read_all_data("./derivatives/erps/erps_final")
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

Keeping consistent file-naming patterns per processing stage (e.g., `erps_final`) allows `read_all_data` and batch analysis functions to discover participant files automatically, while avoiding holding all raw continuous recordings in memory at once.
