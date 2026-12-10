# EEGLAB Import

Import EEGLAB `.set` files (including external `.fdt` data and precomputed ICA weights) into native EegFun data structures.

## Supported Data and Mapping

EEGLAB stores recording headers, trigger definitions, and optional ICA weights/sphere matrices in MATLAB-formatted `.set` files, with the EEG time series either embedded inside `.set` or stored alongside it in an `.fdt` file.

`EegFun.read_eeglab()` inspects the file structure and maps it automatically:

- Continuous or epoched EEG datasets map to `ContinuousData`, `EpochData`, or `ErpData`.
- When ICA weights and sphere matrices are present, `read_eeglab()` returns both the data object and an `InfoIca` structure, which can be plotted directly for component topographies and activations.
- String event labels from EEGLAB are hashed into EegFun's numeric trigger column while keeping the original strings in `:trigger_info`.

After import, `plot_databrowser()` can be used to verify the time series or epochs.


## Code Examples

::: details Show Code

```julia
# Demo: Loading and Processing EEGLAB .set Files
# Note: trigger/event strings are hashed for :triggers, but available in :trigger_info.
# Once loaded, all EegFun functions work as expected.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_eeglab("/path/to/your/data.set")

using EegFun
using GLMakie

# this seems to be a raw continuous data file without any ICA info
dat = EegFun.read_eeglab(EegFun.example_path("data/eeglab/eeglab_data.set"))
EegFun.plot_databrowser(dat)
EegFun.trigger_count(dat)

# this seems to be a epoched data file with ica info
dat, ica = EegFun.read_eeglab(EegFun.example_path("data/eeglab/epochs.set"))
EegFun.plot_databrowser(dat)

# We can plot the ICA activations 
EegFun.plot_topography(ica, component_selection = EegFun.components([1]))
```

:::

## See Also

- [API Reference](../../reference/index.md)
