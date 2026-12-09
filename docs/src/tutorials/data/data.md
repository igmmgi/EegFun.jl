# Data

EegFun stores EEG recordings at each stage of analysis in three core container types (`ContinuousData`, `EpochData`, and `ErpData`), backed by `DataFrame` tables and paired with electrode layout and recording metadata.

## Core Data Structures

| Type | Contents | Underlying Table |
| --- | --- | --- |
| `ContinuousData` | Unsegmented EEG time series with channels, triggers, sampling rate, and metadata | Single `DataFrame` |
| `EpochData` | Event-locked trials grouped by experimental condition | Vector of `DataFrame`s (one per trial) |
| `ErpData` | Trial-averaged event-related potentials | Single `DataFrame` |

## Accessing and Subsetting Data

Four accessors extract specific column groups from any of these types:

- `all_data`: complete table (channels, metadata, and extra columns).
- `channel_data`: EEG electrode columns only.
- `meta_data`: timing and event columns (time, sample index, triggers).
- `extra_data`: derived or auxiliary columns (EOG channels, boolean artifact flags).

Datasets can be segmented around trigger conditions into `EpochData` and narrowed down with channel and sample/time selection predicates to isolate specific electrodes or intervals for downstream analysis.


## Code Examples

::: details Show Code

```julia
# Demo: Data Manipulation
# Shows basic data access, subsetting, and manipulation functions.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

# read raw data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"));

# read and prepare layout file
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"));
EegFun.polar_to_cartesian_xy!(layout)

# create EegFun data structure (EegFun.ContinuousData)
dat = EegFun.create_eegfun_data(dat, layout);

# data/channel access functions
EegFun.all_data(dat)
EegFun.meta_data(dat)
EegFun.channel_data(dat)
EegFun.extra_data(dat) # empty

# some epoched data
epoch_cfg = [EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]])]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-2, 4))

EegFun.all_data(epochs)
EegFun.all_data(epochs, epoch_selection = EegFun.epochs(1:2))
EegFun.meta_data(epochs)
EegFun.meta_data(epochs, epoch_selection = EegFun.epochs(1:2))
EegFun.channel_data(epochs)
EegFun.channel_data(epochs, epoch_selection = EegFun.epochs(1:2))

# We can subset out EegFun datatypes
dat_subset = EegFun.subset(dat, channel_selection = EegFun.channels([:Fp1, :Fp2])) # only Fp1 and Fp2
EegFun.all_data(dat_subset)

dat_subset = EegFun.subset(dat, sample_selection = x -> x.sample .<= 10_000)       # first 10000 samples
EegFun.all_data(dat_subset)

dat_subset = EegFun.subset(dat, sample_selection = x -> x.time .<= 10)             # first 10 seconds
EegFun.all_data(dat_subset)
```

:::

## See Also

- [API Reference](../../reference/index.md)
