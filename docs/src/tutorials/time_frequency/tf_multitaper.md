# TF Multitaper

`tf_multitaper` computes time-frequency power by averaging spectra across multiple orthogonal Slepian tapers. Each taper yields an independent windowed estimate with low spectral leakage, reducing estimation variance at a frequency smoothing bandwidth controlled by the time-bandwidth product (`NW`). The examples below verify frequency recovery on synthetic signals (5, 25, and 35 Hz) before applying multitaper estimation with baseline normalization and edge filtering.

## Cycles, Frequency Spacing, and Time Steps

Set the analysis window length in cycles at each frequency:

```julia
EegFun.tf_multitaper(epochs, cycles = 5)
```

Use 3–5 cycles when temporal precision matters most, 7–10 cycles for narrower frequency resolution, or around 5 cycles as a general EEG starting point.

- **Frequency spacing**: choose linear spacing (`frequencies = 1:1:40`, with finer 0.5 Hz steps for detailed spectra or 2–5 Hz steps for speed) for narrow bands, or logarithmic spacing (`frequencies = logrange(1, 40, length = 30)`) paired with `yscale = :log10` across wider ranges (2–80 Hz).
- **Time steps**: smaller output steps yield smoother time courses at higher computational cost.

## Baseline Correction

Normalize event-related power relative to a pre-stimulus interval during plotting:

```julia
EegFun.plot_tf(
    tf_data,
    baseline_interval = (-0.5, -0.2),
    baseline_method = :db
)
```

## Reference

Cohen, M. X. (2014). *Analyzing Neural Time Series Data: Theory and Practice*. Chapter 16: Multitapers.


## Code Examples

::: details Show Code

```julia
# Demo: Time-Frequency Analysis - Multitaper
# Shows multitaper method for time-frequency analysis with reduced variance.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
@info EegFun.section("TEST 1: Synthetic Signal with Known Frequencies")
#######################################################################

# Generate synthetic signal
sample_rate = 1000.0
times, signal = EegFun.generate_signal(
    400,                                    # n_trials
    [-1.0, 3.0],                            # time_interval
    sample_rate,                            # sample_rate
    [5.0, 25, 35.0],                        # frequencies
    [5.0, 5.0, 5.0],                        # amplitudes
    [[0.1, 0.5], [0.6, 1.0], [1.1, 1.5]],   # time intervals for each freq 
    0.0,                                    # noise amplitude
);
epochs_synthetic = EegFun.signal_to_data(times, signal, :Channel1, sample_rate)
EegFun.plot_epochs(epochs_synthetic, channel_selection = EegFun.channels([:Channel1]))

spectrum = EegFun.freq_spectrum(epochs_synthetic, max_freq = 80.0)
EegFun.plot_channel_spectrum(spectrum, channel_selection = EegFun.channels([:Channel1]))

# tf_multitaper
@time tf_data = EegFun.tf_multitaper(epochs_synthetic, frequencies = 1:1:40, cycles = 5, pad = :both, use_gpu = true)
EegFun.plot_tf(tf_data, yscale = :linear)

tf_data = EegFun.tf_multitaper(epochs_synthetic, frequencies = logrange(1, 40, length = 30), cycles = 5)
EegFun.plot_tf(tf_data, yscale = :log10)

#######################################################################
@info EegFun.section("TEST 2: Cohen Data Chapter 13")
#######################################################################
# This is some data that was presented in Cohen: Analyzin Neural Time Series Data
data_cohen = EegFun.read_data(EegFun.example_path("data/julia/tf/tf_test_epochs.jld2"));

# Figure 13.11 A)
tf_data = EegFun.tf_multitaper(data_cohen, frequencies = logrange(2, 80, length = 30), cycles = 5, time_steps = 0.05, filter_edges = true)
EegFun.plot_tf(tf_data; baseline_interval = (-0.5, -0.2), baseline_method = :db, colorrange = (-3, 3), yscale = :log10, colormap = :jet)
```

:::

## See Also

- [API Reference](../../reference/index.md)
