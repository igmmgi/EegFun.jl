# Condition Operations

Pool epoch conditions before averaging, subtract ERP condition pairs to form difference waves, and collapse multiple ERP conditions into combined averages across single participants or directories of `.jld2` files.

## Condition Operations

| Function | Input | Purpose |
| --- | --- | --- |
| `condition_combine` | `EpochData` | Merge epoch conditions into new groups before averaging (e.g., pooling "Go left" and "Go right" into "Go") |
| `condition_difference` | `ErpData` | Subtract condition pairs such as `[(1, 2), (3, 4)]` to create difference waves (e.g., target minus standard, congruent minus incongruent) |
| `condition_average` | `ErpData` | Average multiple ERP conditions such as `[[1, 2], [3, 4]]` or `[[1, 2, 3, 4]]` to collapse across irrelevant factors |

## Scope and Batch Processing

`condition_combine` runs on trial-level epochs prior to averaging, whereas `condition_difference` and `condition_average` run on averaged ERPs. All three functions also have batch methods that process all matching `.jld2` files in a directory, fitting naturally into a group pipeline: preprocess → combine conditions → average → difference or average waves → grand average.


## Code Examples

::: details Show Code

```julia
# Demo: Condition Operations
# Shows how to combine epoch conditions, compute ERP difference waves,
# and create condition average waves.
# Covers condition_combine, condition_difference, and condition_average.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
# CREATE EXAMPLE DATA
#######################################################################
# Load raw data and do minimal preprocessing
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"))
EegFun.polar_to_cartesian_xy!(layout)

dat = EegFun.create_eegfun_data(dat, layout)

# minimal preprocessing
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 0.1)

# Extract epochs for four conditions
epoch_cfg = [
    EegFun.EpochCondition(name = "Trigger1", trigger_sequences = [[1]]),
    EegFun.EpochCondition(name = "Trigger2", trigger_sequences = [[2]]),
    EegFun.EpochCondition(name = "Trigger3", trigger_sequences = [[3]]),
    EegFun.EpochCondition(name = "Trigger4", trigger_sequences = [[5]]),
]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-0.2, 1.0))
EegFun.baseline!(epochs, (-0.2, 0.0))


#######################################################################
# CONDITION COMBINE (EPOCHS)
#######################################################################

# Combine conditions 1+2 into one group and 3+4 into another
epochs_combined = EegFun.condition_combine(epochs, [[1, 2], [3, 4]])


#######################################################################
# CONDITION DIFFERENCE WAVES (ERPS)
#######################################################################

# Create ERPs from the original four conditions
erps = EegFun.average_epochs(epochs)

# Difference wave: condition 1 minus condition 2
diff_waves = EegFun.condition_difference(erps, [(1, 2)])
EegFun.plot_erp(diff_waves, channel_selection = EegFun.channels([:Cz]))

# Multiple difference pairs
diff_waves = EegFun.condition_difference(erps, [(1, 2), (3, 4)])


#######################################################################
# CONDITION AVERAGE WAVES (ERPS)
#######################################################################

# Average conditions 1 and 2 together, and 3 and 4 together
avg_waves = EegFun.condition_average(erps, [[1, 2], [3, 4]])

# Average all four conditions into one
avg_all = EegFun.condition_average(erps, [[1, 2, 3, 4]])
```

:::

## See Also

- [API Reference](../../reference/index.md)
