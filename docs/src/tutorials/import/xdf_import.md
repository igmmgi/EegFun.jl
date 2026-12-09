# XDF Import

Import Lab Streaming Layer Extensible Data Format (`.xdf`, `.xdfz`, `.xdf.gz`) recordings into `EegFun.ContinuousData`.

## Format and Data Mapping

XDF is the container format produced by LabRecorder (Lab Streaming Layer), storing synchronized multi-modal streams such as continuous EEG time series alongside marker streams.

`EegFun.read_raw_data()` detects `.xdf`, `.xdfz`, and `.xdf.gz` files and calls `read_xdf()` (with optional stream selection, clock synchronization, timestamp dejittering, and clock-reset handling). Passing the returned object to `EegFun.create_eegfun_data()` produces a native `ContinuousData` structure with EEG channels and aligned triggers.



## Code Examples

::: details Show Code

```julia
# Demo: Loading and Processing XDF Files
# Shows how to load Extensible Data Format (.xdf) files,
# create EegFun data structures, apply basic preprocessing,
# and visualize the data.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.xdf")

using EegFun
using GLMakie

# Load raw XDF data
raw_xdf = EegFun.read_raw_data(EegFun.example_path("data/xdf/test1.xdf"))

# Using the fallback auto-generated layout
dat = EegFun.create_eegfun_data(raw_xdf)

EegFun.all_data(dat)
EegFun.meta_data(dat)
EegFun.all_labels(dat)
EegFun.channel_labels(dat)
EegFun.meta_labels(dat)
EegFun.extra_labels(dat) # empty

# Basic preprocessing
EegFun.highpass_filter!(dat, 1.0) # 1 Hz high-pass filter
EegFun.rereference!(dat, :avg)    # Average reference

println("\nTrigger summary:")
EegFun.trigger_count(dat)

# Open interactive databrowser
EegFun.plot_databrowser(dat);
```

:::

## See Also

- [API Reference](../../reference/index.md)
