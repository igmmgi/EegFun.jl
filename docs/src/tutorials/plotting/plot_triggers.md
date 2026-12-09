# Plot Triggers

Trigger inspection tools verify event codes, trial counts, and inter-trigger timing in continuous EEG recordings before epoching.

## Trigger Cleaning

By default, EegFun collapses consecutive duplicate trigger samples into single event onsets. For example, a raw hardware pulse sequence `0 0 1 1 0 0 2 2 2 0` becomes `0 0 1 0 0 0 2 0 0 0`, so sustained port states are counted once per event.

## Diagnostic Functions

- **`trigger_count`**: tabulates occurrence counts for every trigger code to catch missing, duplicate, or unexpected markers (both before and after constructing the EegFun data structure).
- **`plot_trigger_overview`**: plots color-coded trigger occurrences across the full recording timeline.
- **`plot_trigger_timing`**: plots inter-trigger intervals (ITIs) to check stimulus timing precision, jitter, and drift.

Pass `ignore_triggers` to exclude non-experimental markers (such as hardware status pulses or recording boundary codes) from overview and timing plots.


## Code Examples

::: details Show Code

```julia
# Demo: Trigger Visualization
# Shows trigger/event marker visualization in continuous data.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

# read raw data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"));

# basic trigger count from raw file
count = EegFun.trigger_count(dat)

# read and prepare layout file
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"));

# create EegFun data structure (EegFun.ContinuousData)
dat = EegFun.create_eegfun_data(dat, layout);

# basic trigger count from EegFun data structure
count = EegFun.trigger_count(dat)

# trigger overview
EegFun.plot_trigger_overview(dat)

# trigger overview with ignored triggers
EegFun.plot_trigger_overview(dat; ignore_triggers = [3, 253])

# trigger timing i.e, when did each trigger occur and interval between triggers
EegFun.plot_trigger_timing(dat)

# trigger timing with ignored triggers (timing interval is updated)
EegFun.plot_trigger_timing(dat; ignore_triggers = [3])
```

:::

## See Also

- [API Reference](../../reference/index.md)
