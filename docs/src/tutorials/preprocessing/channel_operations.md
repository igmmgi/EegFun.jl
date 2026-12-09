# Channel Operations

Derive bipolar EOG or custom difference channels, average electrodes into region-of-interest (ROI) composites, and remove unwanted non-EEG channels from both data tables and layouts.

## Channel Manipulation Functions

| Function | Purpose | Common Use |
| --- | --- | --- |
| `channel_difference!` | Subtract one channel group from another | Derive vEOG (`Fp1`/`Fp2` minus `IO1`/`IO2`), hEOG (`F9` minus `F10`), or custom bipolar pairs |
| `calculate_eog_channels!` | Compute both vEOG and hEOG from an `EogConfig` | Single-call EOG setup |
| `channel_average!` | Average electrode groups into named composite columns | Frontal or parietal ROI means, or reducing a dataset to averaged channels |
| `channel_delete!` | Remove single or multiple channels from data and layout | Drop non-EEG channels (e.g., photodiode, external reference) |

Non-mutating variants (`channel_average`, `channel_delete`) are also available when you want to keep the original dataset unchanged.


## Code Examples

::: details Show Code

```julia
# Demo: Channel Operations
# Shows how to average, delete, and compute differences between channels.
# Covers channel_average!, channel_delete!, and channel_difference!.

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

# minimal preprocessing
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 0.1)


#######################################################################
# CHANNEL DIFFERENCE (EOG CALCULATION)
#######################################################################

# Vertical EOG: average of upper channels minus average of lower channels
EegFun.channel_difference!(
    dat,
    channel_selection1 = EegFun.channels([:Fp1, :Fp2]),
    channel_selection2 = EegFun.channels([:IO1, :IO2]),
    channel_out = :vEOG,
)
# Horizontal EOG: left minus right
EegFun.channel_difference!(
    dat,
    channel_selection1 = EegFun.channels([:F9]),
    channel_selection2 = EegFun.channels([:F10]),
    channel_out = :hEOG,
)



#######################################################################
# EOG WITH CONFIGURATION
#######################################################################

# Calculate both EOG channels from a configuration
eog_cfg = EegFun.EogConfig(
    vEOG_criterion = 50.0,
    hEOG_criterion = 30.0,
    vEOG_channels = [["Fp1", "Fp2"], ["IO1", "IO2"], ["vEOG"]],
    hEOG_channels = [["F9"], ["F10"], ["hEOG"]],
)
EegFun.calculate_eog_channels!(dat, eog_cfg)


#######################################################################
# CHANNEL AVERAGING
#######################################################################

# Average all channels into a single column
EegFun.channel_average!(dat)

dat.data[!, :avg] # average of all channels

# Average specific channel groups (average of Fp1 and Fp2, average of O1 and O2 with 
# default output labels of :Fp1_Fp2 and :O1_O2)
EegFun.channel_average!(dat, channel_selections = [EegFun.channels([:Fp1, :Fp2]), EegFun.channels([:O1, :O2])])

# Average with custom output labels
EegFun.channel_average!(
    dat,
    channel_selections = [EegFun.channels([:Fp1, :Fp2]), EegFun.channels([:O1, :O2])],
    output_labels = [:avg1, :avg2],
)

# Reduce to just the averaged channels (drops originals)
dat_reduced = EegFun.channel_average(dat, channel_selections = [EegFun.channels([:Fp1, :Fp2])], reduce = true)


#######################################################################
# CHANNEL DELETION
#######################################################################

# Delete a single channel
EegFun.channel_delete!(dat, :avg)
EegFun.channel_delete!(dat, [:Fp1_Fp2, :O1_O2])

# Delete multiple channels
EegFun.channel_delete!(dat, [:vEOG, :hEOG])

# Non-mutating version (returns a copy)
dat_subset = EegFun.channel_delete(dat, [:Fp1, :Fp2])
```

:::

## See Also

- [API Reference](../../reference/index.md)
