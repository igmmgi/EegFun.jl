`plot_channel_spectrum` plots channel power spectral densities (PSD) either directly from EEG data using Welch's method or from pre-computed `SpectrumData` objects, with controls for channel subsets, linear or logarithmic axes, decibel scaling, and frequency limits.

## Multiple Dispatch

| Call | Input | Use Case |
| --- | --- | --- |
| `plot_channel_spectrum(dat)` | Raw/preprocessed data | Quick interactive inspection with Welch's method |
| `plot_channel_spectrum(spectrum)` | `SpectrumData` | Plotting pre-computed spectra with explicit PSD settings |

## Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `channel_selection` | `EegFun.channels()` | Channels to plot |
| `xscale` | `:linear` | `:linear` or `:log10` |
| `yscale` | `:log10` | `:linear` or `:log10` |
| `unit` | `:linear` | `:linear` (μV²/Hz) or `:dB` |
| `max_freq` | `200.0` | Upper frequency limit to display (Hz) |
| `legend` | `true` | Show channel legend |
