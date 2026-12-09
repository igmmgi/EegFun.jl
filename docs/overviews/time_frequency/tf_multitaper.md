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
