# Data Persistence (JLD2)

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


## Code Examples

::: details Show Code

```julia
# Demo: Data Persistence with JLD2
# Shows how to save and load processed EEG data using JLD2 format,
# including EegFun's built-in loading utilities and file organization.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

const DEMO_OUTPUT = "./tutorials/output/"
mkpath(DEMO_OUTPUT)


#######################################################################
# BASIC SAVING AND LOADING
#######################################################################

# Read and prepare some data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout("biosemi72")
EegFun.polar_to_cartesian_xy!(layout)
dat = EegFun.create_eegfun_data(dat, layout)

# Some preprocessing
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 0.1)

# Save continuous data
EegFun.save_data(joinpath(DEMO_OUTPUT, "continuous_data.jld2"), dat)

# Load it back
loaded_dat = EegFun.read_data(joinpath(DEMO_OUTPUT, "continuous_data.jld2"))

# Verify it's the same
EegFun.all_data(loaded_dat) == EegFun.all_data(dat)

EegFun.plot_databrowser(loaded_dat);


#######################################################################
# SAVING EPOCHED DATA
#######################################################################

# Extract epochs
epoch_cfg = [
    EegFun.EpochCondition(name = "Condition1", trigger_sequences = [[1]]),
    EegFun.EpochCondition(name = "Condition2", trigger_sequences = [[2]]),
]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-0.2, 1.0))

# Save all conditions
EegFun.save_data(joinpath(DEMO_OUTPUT, "epochs_all.jld2"), epochs)

# Save individual conditions
EegFun.save_data(joinpath(DEMO_OUTPUT, "epochs_condition1.jld2"), epochs[1])
EegFun.save_data(joinpath(DEMO_OUTPUT, "epochs_condition2.jld2"), epochs[2])

# Load epochs back
loaded_epochs = EegFun.read_data(joinpath(DEMO_OUTPUT, "epochs_all.jld2"))


#######################################################################
# SAVING ERPs
#######################################################################

# Create ERPs
erps = EegFun.average_epochs(epochs)

# Save ERPs
EegFun.save_data(joinpath(DEMO_OUTPUT, "erps.jld2"), erps)

# Load ERPs
loaded_erps = EegFun.read_data(joinpath(DEMO_OUTPUT, "erps.jld2"))


#######################################################################
# SAVING ICA RESULTS
#######################################################################

# Run ICA
EegFun.is_extreme_value!(dat, 100)
ica_result = EegFun.run_ica(dat, sample_selection = EegFun.samples_not(:is_extreme_value_100))

# Save ICA decomposition
EegFun.save_data(joinpath(DEMO_OUTPUT, "ica_decomposition.jld2"), ica_result)

# Load ICA
loaded_ica = EegFun.read_data(joinpath(DEMO_OUTPUT, "ica_decomposition.jld2"))

# Can use loaded ICA with databrowser
EegFun.plot_databrowser(dat, loaded_ica)


#######################################################################
# SAVING MULTIPLE CUSTOM KEYS IN ONE FILE (DIRECT JLD2)
#######################################################################

using JLD2

# Save multiple related objects under custom named keys
jldsave(joinpath(DEMO_OUTPUT, "analysis_results.jld2"); epochs = epochs, erps = erps, ica = ica_result)

# Load specific items
my_epochs = load(joinpath(DEMO_OUTPUT, "analysis_results.jld2"), "epochs")
my_erps = load(joinpath(DEMO_OUTPUT, "analysis_results.jld2"), "erps")

# Or load everything
results = load(joinpath(DEMO_OUTPUT, "analysis_results.jld2"))
results["epochs"]
results["erps"]
results["ica"]


#######################################################################
# EEGFUN DATA LOADING UTILITIES
#######################################################################

# read_data — smart loader that auto-detects EegFun data types from JLD2 files
# Returns EegFunData, Vector{EegFunData}, or nothing
loaded = EegFun.read_data(joinpath(DEMO_OUTPUT, "erps.jld2"))

# read_all_data — batch load all files matching a pattern from a directory
# Useful for loading an entire cohort for group analysis
# all_erps = EegFun.read_all_data("derivatives/erps/erps")

# With participant selection
# all_erps = EegFun.read_all_data("derivatives/erps/erps", EegFun.participants([1, 2, 3]))

#######################################################################
# BATCH LOADING FROM DIRECTORY
#######################################################################

# Suppose you have multiple participant files in a directory:
# - sub-01_epochs.jld2
# - sub-02_epochs.jld2
# - sub-03_epochs.jld2

# Load all participants at once using EegFun's built-in batch loader
# all_participant_epochs = EegFun.read_all_data("my_output_directory/epochs")

# Or select specific participants
# selected_epochs = EegFun.read_all_data("my_output_directory/epochs", EegFun.participants([1, 2, 3]))


#######################################################################
# READING DATA IN PLOT FUNCTIONS
#######################################################################

# Many EegFun plot functions accept file paths directly
EegFun.plot_databrowser(joinpath(DEMO_OUTPUT, "continuous_data.jld2"))
EegFun.plot_databrowser(joinpath(DEMO_OUTPUT, "epochs_all.jld2"))
EegFun.plot_databrowser(joinpath(DEMO_OUTPUT, "continuous_data.jld2"), joinpath(DEMO_OUTPUT, "ica_decomposition.jld2"))
```

:::

## See Also

- [API Reference](../../reference/index.md)
