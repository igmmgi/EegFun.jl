# BrainVision Import

Import BrainVision recordings (`.vhdr`, `.eeg`, `.vmrk`) from Brain Products systems into `EegFun.ContinuousData`.

## File Triplet and Data Mapping

Brain Products amplifiers (BrainAmp, actiCHamp, LiveAmp) store each recording as three files in the same directory with matching base names:

```text
my_recording.vhdr
my_recording.eeg
my_recording.vmrk
```

- `.vhdr`: ASCII header containing channel metadata, sampling rate, and binary encoding (16-bit or 32-bit integer or float).
- `.eeg`: Binary EEG sample data.
- `.vmrk`: ASCII marker file with stimulus triggers, response markers, comments, and segment boundaries.

Passing the path to any of the three files to `EegFun.read_raw_data()` detects the format from the extension and loads the full triplet into an intermediate `BrainVisionData` object. `EegFun.create_eegfun_data()` then converts it to `ContinuousData`, importing all `.vmrk` markers for trigger inspection and epoch extraction.

## Electrode Layouts

BrainVision files do not embed 3D electrode coordinates. Load a matching layout and convert its polar coordinates to Cartesian before topographic plotting or spatial interpolation:

- Brain Products actiCap: `resources/layouts/acticap/`
- EasyCap: `resources/layouts/easycap/`


## Code Examples

::: details Show Code

```julia
# Demo: Loading and Processing BrainVision Files
# Shows how to load BrainVision format files (.vhdr, .eeg, .vmrk),
# create EegFun data structures, apply basic preprocessing,
# and get the triggers/events.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.vhdr")

using EegFun
using GLMakie

# Load raw BrainVision data
# read_raw_data automatically detects BrainVision files (.vhdr, .eeg, or .vmrk)
# You can specify any of the three files; it will find the others, assuming 
# they are in the same directory
dat = EegFun.read_raw_data(EegFun.example_path("data/brainvision/example1.vhdr"))

# EegFun uses the Julia package: BrainVisionDataFormat.jl
# https://github.com/igmmgi/BrainVisionDataFormat.jl
dat.data
dat.header

# Create EegFun data structure
eeg = EegFun.create_eegfun_data(dat)

EegFun.all_data(eeg)
EegFun.meta_data(eeg)
EegFun.all_labels(eeg)
EegFun.channel_labels(eeg)
EegFun.meta_labels(eeg)
EegFun.extra_labels(eeg)

# Check trigger information
# EegFun creates a hash of the marker names for the numeric trigger column
# triggers_info contains the mapping of trigger names to numeric values
println("\nTrigger summary:")
EegFun.trigger_count(eeg)

# Basic preprocessing
EegFun.highpass_filter!(eeg, 1.0) # 1 Hz high-pass
EegFun.rereference!(eeg, :avg)    # Average reference

# Open interactive databrowser
EegFun.plot_databrowser(eeg);
```

:::

## See Also

- [API Reference](../../reference/index.md)
