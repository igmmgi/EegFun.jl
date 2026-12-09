# Triggers

Inspect event trigger counts, timing, and multi-event sequences in continuous EEG recordings to verify stimulus and response coding before epoch extraction.

## Trigger Utilities

| Function | Purpose |
| --- | --- |
| `trigger_count` | Tabulate raw and cleaned occurrences of each trigger code |
| `search_sequence` | Locate sample indices matching trigger patterns |
| `plot_trigger_overview` | Plot trigger frequency distribution |
| `plot_trigger_timing` | Plot trigger latencies and inter-event timing |

## Sequence Matching Patterns

`search_sequence` matches flexible trigger definitions:

- Single values: `1` finds every onset of trigger 1.
- Multi-trigger sequences: `[1, 2]` matches a cue followed by a target.
- Wildcards: `:any` matches any intervening trigger between specified codes.
- Ranges: `1:5` matches trigger codes 1 through 5.
- Alternatives (OR logic): `[[1, 2], [3, 4]]` matches either sequence.


## Code Examples

::: details Show Code

```julia
# Demo: Triggers
# Shows how to inspect, count, and search for trigger sequences in EEG data.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
# LOAD DATA
#######################################################################

dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"))
EegFun.polar_to_cartesian_xy!(layout)
dat = EegFun.create_eegfun_data(dat, layout)


#######################################################################
# TRIGGER OVERVIEW
#######################################################################

# Count how often each trigger occurs (raw and cleaned)
trigger_info = EegFun.trigger_count(dat)

# View the trigger table
trigger_info

# Access the underlying DataFrame
trigger_info.data


#######################################################################
# SEARCH FOR TRIGGER SEQUENCES
#######################################################################

# Find all onsets of trigger value 1
idx = EegFun.search_sequence(dat.data.trigger, 1)

# Find a two-trigger sequence (e.g., warning cue followed by target)
idx = EegFun.search_sequence(dat.data.trigger, [1, 2])

# Find a sequence while ignoring zeros between triggers
idx = EegFun.search_sequence(dat.data.trigger, [1, 2], ignore_values = [0])


#######################################################################
# WILDCARDS AND RANGES
#######################################################################

# Use :any wildcard to match any trigger between two specific triggers
idx = EegFun.search_sequence(dat.data.trigger, [1, :any, 2])

# Use ranges to match a set of trigger values
idx = EegFun.search_sequence(dat.data.trigger, [1:5])     # triggers 1 through 5
idx = EegFun.search_sequence(dat.data.trigger, [1:3, 10:12])  # multiple ranges


#######################################################################
# MULTIPLE SEQUENCES (OR LOGIC)
#######################################################################

# Find onsets where any of several sequences occurs
idx = EegFun.search_sequence(dat.data.trigger, [[1, 2], [3, 4]])


#######################################################################
# VISUALIZE TRIGGERS
#######################################################################

# Plot trigger timing overview
EegFun.plot_trigger_overview(dat)
EegFun.plot_trigger_timing(dat)
```

:::

## See Also

- [API Reference](../../reference/index.md)
