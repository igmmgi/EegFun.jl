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
