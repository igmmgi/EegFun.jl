`tf_morlet` decomposes epoched EEG into time-varying spectral power and phase by convolving the signal with complex Morlet wavelets (sinusoids tapered by a Gaussian envelope to limit spectral leakage). The examples below verify recovery on synthetic oscillations (5, 25, and 35 Hz) before comparing cycle counts, frequency spacing, and baseline normalization on real epochs.

## Controlling Time-Frequency Resolution (`cycles`)

The `cycles` argument sets the trade-off between temporal and spectral precision:

- **Fixed cycles** (e.g., `cycles = 5`): keeps the number of cycles constant across frequencies, producing broader temporal windows (finer frequency precision) at low frequencies and narrower windows (finer time precision) at high frequencies.
- **Variable cycles** (e.g., `cycles = (3, 10)`): scales cycles linearly from fewer cycles at low frequencies (preserving temporal localization) to more cycles at high frequencies (improving spectral precision).

## Frequency Spacing

- **Linear spacing** (`frequencies = 1:1:40`): constant Hz steps, well suited to narrow frequency bands.
- **Logarithmic spacing** (`frequencies = logrange(1, 40, length = 30)`): proportional frequency steps for wide ranges (e.g., 2–80 Hz); pair with `yscale = :log10` when plotting.

## Baseline Correction and Edge Effects

Normalize power to a pre-stimulus baseline to isolate event-related synchronization and desynchronization:

```julia
baseline_interval = (-0.5, -0.2)  # Pre-stimulus baseline
baseline_method = :db             # Decibel conversion (10*log10(activity/baseline))
```

Supported baseline methods include `:db` (decibel power ratio), `:percent` (percent change from baseline), and `:zscore`.

Control wavelet edge contamination with mirror padding or edge trimming:

```julia
EegFun.tf_morlet(epochs, pad = :both)         # Mirror padding
EegFun.tf_morlet(epochs, filter_edges = true) # Remove edge samples
```

## Reference

Cohen, M. X. (2014). *Analyzing Neural Time Series Data: Theory and Practice*. Chapter 12: Morlet Wavelets and Wavelet Convolution.
