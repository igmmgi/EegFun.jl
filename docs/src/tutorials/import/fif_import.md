# FIF Import

Import Functional Image Format (`.fif` / `.fiff`, MNE-Python) recordings into `EegFun.ContinuousData` and run basic preprocessing and inspection.

## Format and Data Mapping

FIF is the native recording format of Neuromag/Elekta systems and MNE-Python, storing continuous EEG/MEG time series, channel metadata, and stimulus/trigger channels.

`EegFun.read_raw_data()` detects `.fif` and `.fiff` files and loads the raw recording; `EegFun.create_eegfun_data()` converts it into `ContinuousData`. If no external `.csv` layout is provided, a fallback layout is built from the channel labels in the recording.



## Code Examples

::: details Show Code

```julia
# Demo: Loading and Processing FIF Files
# Shows how to load Functional Image Format (.fif) files,
# create EegFun data structures, apply basic preprocessing,
# and visualize the data.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.fif")

using EegFun
using GLMakie

# Load raw FIF data
raw_fif = EegFun.read_raw_data(EegFun.example_path("data/fif/test_raw.fif"))

# Using the fallback auto-generated layout (if you don't have a specific .csv layout)
dat = EegFun.create_eegfun_data(raw_fif)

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
