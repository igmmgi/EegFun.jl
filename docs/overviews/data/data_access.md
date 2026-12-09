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
