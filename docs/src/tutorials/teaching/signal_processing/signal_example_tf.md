# Signal Example: Time-Frequency Analysis

Interactive comparison of three time-frequency decomposition methods (Morlet wavelet, STFT, and Multitaper) on a synthetic multi-component signal, with controls for baseline normalization and frequency-axis scaling.

![Signal Example 3](../../../public/tutorials/signal_example_tf.png)

## What It Shows

| Row | Plot | Description |
|-----|------|-------------|
| 1 | Time Domain | Synthetic signal averaged across 20 trials (dashed line marks t = 0) |
| 2 | Time-Frequency Map | Power heatmap from the selected method, optionally baseline-corrected |

Up to three independent frequency components can be active at once, each with its own onset–offset interval, allowing side-by-side comparison of how each method resolves overlapping signals across frequency bands and latencies.

## Heisenberg's Uncertainty Principle

Time and frequency resolution trade off inversely: tightening precision in one domain widens uncertainty in the other. Each TF method makes a different choice on that trade-off:

| Method | Window | Resolution trade-off |
|--------|--------|----------------------|
| **Morlet Wavelet** | Gaussian, adaptive | At 10 Hz: wide window → sharp frequency, coarser time. At 40 Hz: narrow window → sharp time, coarser frequency. The window scales automatically with frequency. |
| **STFT (Hanning)** | Hanning, fixed | Fixed window length across all frequencies → uniform resolution (a 233 ms window yields ~4 Hz frequency resolution at every band). |
| **Multitaper (DPSS)** | Slepian tapers, adaptive | Averages spectral estimates across multiple orthogonal tapers, reducing estimation variance at the cost of slight frequency smoothing. |

> **Cohen (2014)**: Ch. 12–13 (Morlet wavelets and convolution), Ch. 15 (short-time FFT), Ch. 16 (multitaper).

## Baseline Normalization

Raw TF power varies with electrode impedance, skull distance, and 1/f scaling across frequencies, so absolute power is rarely comparable across frequencies or participants. Baseline normalization expresses power relative to a reference window (typically pre-stimulus):

| Method | Formula | Range | When to use |
|--------|---------|-------|-------------|
| **None** | raw power | unbounded | Inspecting raw power (rarely comparable across bands) |
| **dB** | 10·log₁₀(P / BL) | unbounded, 0 at baseline | Standard for EEG: log compression handles the wide 1/f dynamic range |
| **% Change** | 100·(P − BL) / BL | unbounded, 0 at baseline | Direct percentage change relative to baseline |
| **Z-score** | (P − BL_mean) / BL_std | z-units | Group-level comparison; requires stable baseline SD |
| **Relative** | P / BL_mean | ratio, 1 at baseline | Clean background; less comparable across wide frequency spans |
| **Rel. Change** | (P − BL) / BL | ratio, 0 at baseline | Equivalent to % Change without the ×100 factor |
| **Norm. Change** | (P − BL) / (P + BL) | −1 to +1 | Bounded scale sensitive to small changes in low-SNR regions |
| **Absolute** | P − BL | same units as power | Rarely used due to frequency-dependent 1/f power bias |

The baseline window defaults to −1.0 to 0.0 s (pre-stimulus) and can be moved anywhere in the epoch with the `IntervalSlider`.

> **Cohen (2014)**: Ch. 18 (time-frequency power and baseline normalizations).

## Things to Try

**1. The resolution trade-off (Morlet)**

Enable Comp 1 (10 Hz, 0.0–0.8 s) with baseline = dB. Sweep **Param** from 3 to 12 cycles: higher cycle counts narrow the power distribution in frequency while smearing it in time, and lower cycle counts do the reverse.

**2. Morlet vs. STFT on the same signal**

Add Comp 3 (40 Hz, 1.0–2.0 s) and switch between Morlet and STFT at Param = 7:

- STFT produces identical rectangular footprints regardless of frequency.
- Morlet produces a temporally wider 10 Hz region and a narrower 40 Hz region because its window adapts with frequency.

**3. STFT onset artifact**

Set Param = 3 (100 ms window), enable only Comp 1, set baseline = None, and switch to STFT. As the fixed Hanning window crosses the abrupt onset at t = 0, it captures successive partial phases of the 10 Hz wave and produces a structured onset ripple. Switching to Morlet reduces this transition artifact because of the smoother Gaussian taper.

**4. Multitaper variance reduction**

Enable all three components with Noise = 2.0 and toggle between Morlet and Multitaper. The Multitaper estimate is less noisy because averaging across orthogonal Slepian tapers reduces variance without imposing extra spatial/temporal blur.

**5. Baseline contamination**

Keep all three components active with baseline = dB and drag the baseline window into the stimulus period: including signal power in the baseline reference biases post-stimulus normalization downward. Move the window back to pre-stimulus (−1.0 to 0.0 s) to restore accurate dB changes.

**6. Log frequency axis**

Enable the **Log** toggle. Lower frequencies (1–10 Hz) expand visually while higher frequencies compress, matching the 1/f spectral distribution of EEG.

## Controls

| Control | Range | Description |
|---------|-------|-------------|
| Method | Morlet / STFT / Multitaper | TF decomposition method |
| Param | 3–12 | Cycles (Morlet/Multitaper) or window ≈ N/30 Hz in ms (STFT) |
| Noise | 0.5–5 | Amplitude of additive white noise per trial |
| Baseline | None / dB / % Change / … | Baseline correction method (all EegFun `tf_baseline` types) |
| Window | −1.0–2.0 s | Baseline time window (`IntervalSlider`) |
| Freq scale | Linear / Log | Toggle log₁₀ y-axis on the TF map |
| Comp 1/2/3 (toggle) | on/off | Enable or disable each component |
| Freq (×3) | 1–40 Hz | Component frequency |
| Amp (×3) | 0–5 | Component amplitude |
| Interval (×3) | −1.0–2.0 s | Component onset–offset window (`IntervalSlider`) |

## See Also

- Cohen, M. X. (2014). *Analyzing Neural Time Series Data*. MIT Press, Section III: Frequency and Time-Frequency Domains Analyses.
- [Signal Example: Sampling](signal_example_sampling.md): Nyquist theorem and sampling
- [Signal Example: Composition](signal_example_composition.md): signal composition and filtering
- [Signal Example: Convolution](signal_example_convolution.md): sliding kernels including Morlet wavelets

## Code

```julia
using EegFun
EegFun.signal_example_tf()
```
