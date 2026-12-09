Time-frequency post-processing functions mirror EegFun's ERP API and dispatch on `TimeFreqData`, updating both `data_power` and `data_phase` DataFrames consistently.

## Core Functions

| Function | Purpose |
| --- | --- |
| `tf_baseline!` / `tf_baseline` | Apply baseline correction (`:db`, `:absolute`, `:relative`, `:relchange`, `:normchange`, `:zscore`, `:percent`) |
| `channel_average!` / `channel_average` | Average electrode groups into ROI channels (pass `reduce = true` to drop original channels) |
| `channel_difference!` / `channel_difference` | Compute channel contrasts such as hemispheric laterality |
| `condition_average` | Pool power across conditions |
| `condition_difference` | Subtract one condition's power from another |
| `grand_average` | Group by condition and average across participants loaded via `read_all_data` |

## Usage Notes

Apply `tf_baseline!` (most commonly `:db` for EEG power) after decomposition and before group statistics. Baseline normalization cannot be applied twice to the same object; recompute or reload unbaselined TF data if you need to change the baseline interval or method.
