# Data Access

Inspect tables, metadata, channel subsets, and dimensions across `ContinuousData`, `EpochData`, and `ErpData` without manually indexing internal struct fields.

## Column Accessors and Dimensions

| Function | Returns |
| --- | --- |
| `all_data` | Full `DataFrame` (metadata, EEG channels, and extra columns) |
| `meta_data` | Metadata columns only (time, sample index, triggers) |
| `channel_data` | EEG electrode columns only |
| `extra_data` | Derived and auxiliary columns (EOG channels, artifact flags) |
| `channel_labels` | Vector of EEG channel names as `Symbol`s |

All access functions share the same interface across `ContinuousData`, `EpochData`, and `ErpData`. When applied to `EpochData`, pass `epoch_selection` to restrict output to specific trials. Use `n_epochs` and `n_values` to query trial counts and sample counts directly.

## Quick Previews

- `head(dat)` and `tail(dat)` print the first or last rows of a dataset (5 rows by default).
- `viewer(dat)` opens the data table in VS Code's interactive table viewer, falling back to console output outside VS Code.


## Code Examples

::: details Show Code

```julia
# Demo: Data Access and Inspection
# Shows how to inspect and navigate EegFun data structures using
# head, tail, viewer, and other access utilities.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
# LOAD SOME DATA
#######################################################################
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"))
EegFun.polar_to_cartesian_xy!(layout)
dat = EegFun.create_eegfun_data(dat, layout)


#######################################################################
# DATA ACCESS FUNCTIONS
#######################################################################

# Get all data as a DataFrame
EegFun.all_data(dat)

# Get only metadata columns (time, sample, triggers, etc.)
EegFun.meta_data(dat)

# Get only EEG channel columns
EegFun.channel_data(dat)

# Get extra/derived columns (EOG flags, etc.) — empty until calculated
EegFun.extra_data(dat)

# Get specific channel labels
EegFun.channel_labels(dat)

# Get the filename
EegFun.file_name(dat)


#######################################################################
# HEAD AND TAIL — Quick Data Preview
#######################################################################

# View the first rows (default: 5)
EegFun.head(dat)

# View the first 10 rows
EegFun.head(dat, n = 10)

# View the last rows (default: 5)
EegFun.tail(dat)

# View the last 20 rows
EegFun.tail(dat, n = 20)


#######################################################################
# VIEWER — VS Code Integration
#######################################################################

# If in VS Code, opens data in the table viewer; otherwise prints to console
EegFun.viewer(EegFun.all_data(dat))


#######################################################################
# DATA ACCESS WITH EPOCHS
#######################################################################

# Create some epochs
epoch_cfg = [EegFun.EpochCondition(name = "Cond1", trigger_sequences = [[1]])]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-0.2, 1.0))

# Access with epoch selection
EegFun.all_data(epochs, epoch_selection = EegFun.epochs(1:3))
EegFun.channel_data(epochs, epoch_selection = EegFun.epochs(1))

# Head and tail work on all data types
EegFun.head(epochs[1])
EegFun.tail(epochs[1])

# Get number of epochs, channels, etc.
EegFun.n_epochs(epochs[1])
EegFun.n_channels(epochs[1])
```

:::

## See Also

- [API Reference](../../reference/index.md)
