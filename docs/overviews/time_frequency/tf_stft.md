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
