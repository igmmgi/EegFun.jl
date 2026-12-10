# TF STFT

`tf_stft` computes spectrograms with the Short-Time Fourier Transform (STFT) by applying a tapered window (such as Hann or Tukey) to sliding signal segments and computing the FFT at each step. The examples below verify recovery on synthetic signals (5, 25, and 35 Hz) before comparing fixed-window and cycle-based settings on EEG epochs.

## Window Length, Cycles, and Time Steps

Specify a fixed window duration in seconds (longer windows such as 500 ms improve frequency resolution; shorter windows such as 200 ms improve temporal resolution):

```julia
EegFun.tf_stft(epochs, window_length = 0.5)  # 500 ms windows
```

Alternatively, specify the number of cycles per frequency for frequency-adaptive windows similar to Morlet wavelets:

```julia
EegFun.tf_stft(epochs, cycles = 7)
```

Control the temporal grid spacing with `time_steps` (smaller steps produce smoother time courses at higher runtime):

```julia
EegFun.tf_stft(epochs, window_length = 0.5, time_steps = 0.005)  # 5 ms steps
```

## Frequency Spacing, Baseline, and Edge Trimming

Use linear spacing (`frequencies = 2:1:80`) for narrow bands or logarithmic spacing (`frequencies = logrange(2, 80, length = 100)`) paired with `yscale = :log10` across wide ranges. Pass `filter_edges = true` to remove boundary samples distorted by windowing.

Normalize power relative to a pre-stimulus baseline when plotting:

```julia
EegFun.plot_tf(
    tf_data,
    baseline_interval = (-0.5, -0.2),
    baseline_method = :db,
    colorrange = (-3, 3)
)
```

## Reference

Cohen, M. X. (2014). *Analyzing Neural Time Series Data: Theory and Practice*. Chapter 15: Short-Time FFT.


## Code Examples

::: details Show Code

```julia
# Demo: Time-Frequency Analysis - STFT
# Shows Short-Time Fourier Transform for time-frequency analysis.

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
# EegFun.plot_epochs(epochs_synthetic, channel_selection = EegFun.channels([:Channel1]))

spectrum = EegFun.freq_spectrum(epochs_synthetic, max_freq = 80.0)
EegFun.plot_channel_spectrum(spectrum, channel_selection = EegFun.channels([:Channel1]))

# tf_stft
@time tf_data = EegFun.tf_stft(epochs_synthetic, frequencies = 1:1:40, window_length = 0.5, pad = :both, use_gpu = true)
EegFun.plot_tf(tf_data, yscale = :linear)

tf_data = EegFun.tf_stft(epochs_synthetic, frequencies = logrange(1, 40, length = 30), window_length = 0.5)
EegFun.plot_tf(tf_data, yscale = :log10)

#######################################################################
@info EegFun.section("TEST 2: Cohen Data Chapter 13")
#######################################################################
# This is some data that was presented in Cohen: Analyzin Neural Time Series Data
data_cohen = EegFun.read_data(EegFun.example_path("data/julia/tf/tf_test_epochs.jld2"));

# Figure 13.11 A)
tf_data =
    EegFun.tf_stft(data_cohen, frequencies = logrange(2, 80, length = 100), window_length = 0.5, time_steps = 0.001, filter_edges = true)
EegFun.plot_tf(tf_data; baseline_interval = (-0.5, -0.2), baseline_method = :db, colorrange = (-3, 3), yscale = :log10, colormap = :jet)

# Figure 13.11 A)
tf_data = EegFun.tf_stft(data_cohen, frequencies = 2:1:80, cycles = 7, time_steps = 0.005, filter_edges = false)
EegFun.plot_tf(tf_data; baseline_interval = (-0.5, -0.2), baseline_method = :db, colorrange = (-3, 3), yscale = :linear, colormap = :jet)

# Figure 13.14 A)
tf_data =
    EegFun.tf_stft(data_cohen, frequencies = logrange(2, 80, length = 30), window_length = 0.5, time_steps = 0.005, filter_edges = true)
EegFun.plot_tf(tf_data; baseline_interval = (-0.5, -0.2), baseline_method = :db, colorrange = (-3, 3), yscale = :log10, colormap = :jet)

# Figure 13.14 B)
tf_data =
    EegFun.tf_stft(data_cohen, frequencies = logrange(2, 80, length = 30), window_length = 0.5, time_steps = 0.005, filter_edges = true)
EegFun.plot_tf(tf_data; baseline_interval = (-0.5, -0.2), baseline_method = :db, colorrange = (-3, 3), yscale = :log10, colormap = :jet)

# Figure 13.14 C)
tf_data = EegFun.tf_stft(data_cohen, frequencies = logrange(2, 80, length = 30), cycles = 5, time_steps = 0.005, filter_edges = true)
EegFun.plot_tf(tf_data; baseline_interval = (-0.5, -0.2), baseline_method = :db, colorrange = (-3, 3), yscale = :log10, colormap = :jet)
```

:::

## See Also

- [API Reference](../../reference/index.md)
