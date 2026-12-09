# Resample

Change the sampling rate of `ContinuousData`, `EpochData`, or `ErpData` to a positive integer target rate (e.g., 2048 Hz → 512 Hz or 256 Hz) using `EegFun.resample` or `EegFun.resample!`.

## Downsampling and the Nyquist Limit

Downsampling cuts memory and disk overhead, speeds up ICA, filtering, time-frequency decomposition, and MVPA decoding, and brings multi-site datasets acquired at different rates onto a shared time grid. Inspect the current rate with `EegFun.sample_rate(dat)`.

The target sampling rate must strictly exceed twice the highest frequency of interest (the Nyquist frequency):

- 256 Hz (Nyquist = 128 Hz): sufficient for standard ERP analyses below 40 Hz.
- 512 Hz (Nyquist = 256 Hz): suitable for time-frequency analyses and gamma oscillations up to ~100 Hz.
- 1000 Hz (Nyquist = 500 Hz): preserves higher-frequency activity and fine temporal resolution.

## Anti-Aliasing, Padding, and Metadata Preservation

`EegFun.resample` constructs a polyphase anti-aliasing filter (`DSP.resample` / `DSP.resample_filter`) and applies mirror padding at segment boundaries to suppress edge transients:

```julia
dat_512 = EegFun.resample(dat, 512) # Resample to 512 Hz
dat_256 = EegFun.resample(dat, 256) # Resample to 256 Hz
```

Event triggers and extra channels (such as EOG signals and boolean artifact flags) are mapped onto the new sample grid automatically:

```julia
EegFun.trigger_count(dat)      # Original trigger counts
EegFun.trigger_count(dat_256)  # Preserved after resampling
```


## Code Examples

::: details Show Code

```julia
# Demo: Resampling
# Shows how to resample EEG data to a target sampling rate (Hz).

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

EegFun.sample_rate(dat)      # current sample rate (Hz)
EegFun.trigger_count(dat)    # current triggers in file
EegFun.plot_databrowser(dat) # view current data

dat_512 = EegFun.resample(dat, 512) # resample to 512 Hz (polyphase anti-aliasing)
EegFun.sample_rate(dat_512)         # 512 Hz
EegFun.trigger_count(dat_512)       # triggers are preserved
EegFun.plot_databrowser(dat_512)    # view resampled data

dat_256 = EegFun.resample(dat, 256) # resample to 256 Hz
EegFun.sample_rate(dat_256)         # 256 Hz
EegFun.trigger_count(dat_256)       # triggers are preserved
EegFun.plot_databrowser(dat_256)    # view resampled data
```

:::

## See Also

- [API Reference](../../reference/index.md)
