Import EEGLAB `.set` files (including external `.fdt` data and precomputed ICA weights) into native EegFun data structures.

## Supported Data and Mapping

EEGLAB stores recording headers, trigger definitions, and optional ICA weights/sphere matrices in MATLAB-formatted `.set` files, with the EEG time series either embedded inside `.set` or stored alongside it in an `.fdt` file.

`EegFun.read_eeglab()` inspects the file structure and maps it automatically:

- Continuous or epoched EEG datasets map to `ContinuousData`, `EpochData`, or `ErpData`.
- When ICA weights and sphere matrices are present, `read_eeglab()` returns both the data object and an `InfoIca` structure, which can be plotted directly for component topographies and activations.
- String event labels from EEGLAB are hashed into EegFun's numeric trigger column while keeping the original strings in `:trigger_info`.

After import, `plot_databrowser()` can be used to verify the time series or epochs.
