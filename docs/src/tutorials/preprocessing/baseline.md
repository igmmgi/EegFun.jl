# Baseline

Baseline correction removes slow DC offsets and trial-to-trial voltage drift from continuous, epoched, or averaged ERP data by referencing amplitudes to a chosen baseline window or subtracting a linear trend.

## Methods

- `baseline` / `baseline!`: subtracts the mean voltage over a specified baseline interval (commonly -200 to 0 ms before stimulus onset) or at a single time point (e.g., `t = 0` or `t = 0.5`). This is the standard ERP approach when pre-stimulus activity is stable.
- `detrend` / `detrend!`: subtracts the least-squares linear trend (`type = :linear`) estimated across the full epoch/recording or within a pre-stimulus `interval_selection`. Useful when slow linear drifts distort single trials or ERPs.

## Methodological Considerations

Apply baseline correction after filtering and either prior to averaging or directly on averaged ERPs, keeping the chosen interval identical across conditions and participants and documenting it in the methods section.

Visually inspect the baseline window to confirm it is stable and free from carryover from the previous trial. Standard pre-stimulus baseline correction assumes neutral brain activity before `t = 0`, an assumption that can break down with very short inter-trial intervals, anticipatory motor or cognitive preparation, or sustained activity from preceding trials.


## Code Examples

::: details Show Code

```julia
# Demo: Baseline Correction
# Shows baseline correction on continuous, epoched, and ERP data using
# different baseline intervals and visualizes the effects.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

# read raw data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"));

# read and prepare layout file
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"));
EegFun.polar_to_cartesian_xy!(layout)

# create EegFun data structure (EegFun.ContinuousData)
dat = EegFun.create_eegfun_data(dat, layout);

# Plot 
EegFun.plot_databrowser(dat) # DC shift visible

# Baseline stuff and replot 
EegFun.baseline!(dat)
EegFun.plot_databrowser(dat) # now zero mean over all samples (reduced DC shift)

# NB. such DC shift is removed when applying a high-pass filter (e.g., 0.1 Hz)

# baseline to timepoint 
EegFun.baseline!(dat, (0, 0)); # timepoint = 0
EegFun.plot_databrowser(dat)

# EpochData
# Some minimal preprocessing (average reference and highpass filter)
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 0.1)

# Create some epoched data
epoch_cfg = [
    EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]]),
    EegFun.EpochCondition(name = "ExampleEpoch2", trigger_sequences = [[2]]),
]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-0.2, 1.0))  # -200 to 1000 ms

EegFun.plot_epochs(epochs, channel_selection = EegFun.channels([:Fp1]))

EegFun.baseline!(epochs, (0.0, 0.0)) # baseline to t=0
EegFun.plot_epochs(epochs, channel_selection = EegFun.channels([:Fp1]))

EegFun.baseline!(epochs, (0.5, 0.5)) # baseline to t=0.5 (just for demo purposes!)
EegFun.plot_epochs(epochs, channel_selection = EegFun.channels([:Fp1]))

EegFun.baseline!(epochs, (-0.2, 0.0)) # baseline from -200 to 0 ms t=0 (common pre-event baseline)
EegFun.plot_epochs(epochs, channel_selection = EegFun.channels([:Fp1]))


# Create some ERP data
erps = EegFun.average_epochs(epochs)

EegFun.plot_erp(erps, channel_selection = EegFun.channels([:Fp1]))

EegFun.baseline!(erps, (0.0, 0.0)) # baseline to t=0
EegFun.plot_erp(erps, channel_selection = EegFun.channels([:Fp1]))

EegFun.baseline!(erps, (0.5, 0.5)) # baseline to t=0.5 (just for demo purposes!)
EegFun.plot_erp(erps, channel_selection = EegFun.channels([:Fp1]))

EegFun.baseline!(erps, (-0.2, 0)) # baseline to t=-0.2 to 0.0
EegFun.plot_erp(erps, channel_selection = EegFun.channels([:Fp1]))

# We can see the influence of baseline interval interactively using the plot_erp_measurement_gui
EegFun.plot_erp_measurement_gui(erps)

# Linear detrending (removes slow linear voltage ramps per channel / per epoch)
epochs_detrended = EegFun.detrend(epochs)                              # fit linear trend across full epoch
epochs_pre_dt = EegFun.detrend(epochs; interval_selection = (-0.2, 0)) # fit pre-stimulus linear trend only
EegFun.plot_epochs(epochs_detrended, channel_selection = EegFun.channels([:Fp1]))
```

:::

## See Also

- [API Reference](../../reference/index.md)
