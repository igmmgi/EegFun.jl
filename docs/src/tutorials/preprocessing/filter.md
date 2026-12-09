# Filter

Apply high-pass and low-pass temporal filters to remove slow baseline drifts and high-frequency noise (such as muscle activity and line-noise harmonics) outside the frequency band of interest.

## Filter Functions

| Function | Purpose | Typical Use |
| --- | --- | --- |
| `highpass_filter!` | Attenuate frequencies below cutoff | 0.1 Hz for ERP analysis; 1 Hz before ICA |
| `lowpass_filter!` | Attenuate frequencies above cutoff | 30–40 Hz for ERP analysis; anti-aliasing before resampling |
| `create_highpass_filter` | Build a high-pass filter object for inspection | Inspect magnitude and phase response |
| `create_lowpass_filter` | Build a low-pass filter object for inspection | Compare filter orders and methods |
| `plot_filter_response` | Plot filter frequency response | Verify roll-off and passband behaviour |

Both `highpass_filter!` and `lowpass_filter!` accept `channel_selection` to filter specific electrodes only.

## IIR vs. FIR

- IIR (default): Butterworth filter; fast with few parameters and well suited for routine preprocessing.
- FIR: windowed-sinc filter; linear phase, preferred when preserving exact waveform timing and phase relationships is critical.


## Code Examples

::: details Show Code

```julia
# Demo: Filtering
# Shows how to apply high-pass and low-pass filters to EEG data,
# compare IIR and FIR methods, and visualize filter characteristics.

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


#######################################################################
# HIGH-PASS FILTER
#######################################################################

# Remove slow drifts with a 0.1 Hz high-pass (standard for ERPs)
EegFun.highpass_filter!(dat, 0.1)
# EegFun.highpass_filter!(dat, 0.1, filter_method="fir")

# Stronger high-pass for ICA preprocessing (1 Hz)
dat_ica = copy(dat)
EegFun.highpass_filter!(dat_ica, 1.0)


#######################################################################
# LOW-PASS FILTER
#######################################################################

# Remove high-frequency noise (30 Hz low-pass)
EegFun.lowpass_filter!(dat, 30.0)

# Anti-aliasing filter before downsampling (40 Hz)
EegFun.lowpass_filter!(dat, 40.0, order = 3)


#######################################################################
# FILTER SPECIFIC CHANNELS
#######################################################################

# Apply filter to only certain channels
EegFun.lowpass_filter!(dat, 30.0, channel_selection = EegFun.channels([:Cz, :Pz, :Fz]))


#######################################################################
# IIR vs FIR FILTERS
#######################################################################

# Default: IIR (Butterworth) — fast, good for most uses
EegFun.highpass_filter!(dat, 0.1, filter_method = "iir", order = 1)

# FIR (windowed sinc) — linear phase, better for time-domain analysis
EegFun.highpass_filter!(dat, 0.1, filter_method = "fir")


#######################################################################
# VISUALIZE FILTER RESPONSE
#######################################################################

# Create a filter object for inspection
filt = EegFun.create_highpass_filter(0.1, 2048.0)
EegFun.plot_filter_response(filt)

filt_lp = EegFun.create_lowpass_filter(30.0, 2048.0)
EegFun.plot_filter_response(filt_lp)

# Compare IIR vs FIR
filt_iir = EegFun.create_highpass_filter(0.1, 2048.0, filter_method = "iir")
filt_fir = EegFun.create_highpass_filter(0.1, 2048.0, filter_method = "fir")
EegFun.plot_filter_response(filt_iir)
EegFun.plot_filter_response(filt_fir)
```

:::

## See Also

- [API Reference](../../reference/index.md)
