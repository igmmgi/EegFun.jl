# Signal Example: Convolution

Interactive simulator of discrete convolution by sliding a kernel across a signal, with three kernel types including a Morlet wavelet to connect time-domain filtering and time-frequency analysis.

![Signal Example Convolution](../../../public/tutorials/signal_example_convolution.png)

## What It Shows

| Row | Plot | Description |
|-----|------|-------------|
| 1 | Signal + Kernel | Input signal with the kernel overlaid at the current position (the shaded band marks the overlap region) |
| 2 | Output | Convolution output accumulated up to the current kernel position (for the Wavelet kernel, the amplitude envelope) |

## Key Concept

Convolution computes, at each time point *t*, the weighted sum of the signal under the flipped kernel:

```math
(x * h)[t] = \sum_{\tau} x[\tau] \cdot h[t - \tau]
```

- **Gaussian**: smooth low-pass filter that suppresses fast noise while preserving slow waves.
- **Boxcar**: running average with sharper time-domain edges (and corresponding sidelobes in frequency).
- **Wavelet (Morlet)**: `Gaussian × cos(2πfτ)`, a frequency-selective kernel whose output amplitude envelope tracks how much of *Wavelet Freq* is present at each time point (one frequency row of a time-frequency spectrogram).

## Controls

| Control | Applies to | Description |
|---------|------------|-------------|
| Kernel Position | All | Scrub the kernel across the signal as the output accumulates |
| Kernel Width | Gaussian / Boxcar | Total span of the kernel (label updates to "→ eff. X ms" in Wavelet mode) |
| Cycles | Wavelet | Number of oscillations in the kernel (more cycles = finer frequency resolution, coarser time resolution) |
| Wavelet Freq | Wavelet | Target frequency to detect |
| Signal Freq | All | Frequency of the input signal |
| Noise | All | Additive Gaussian noise |
| Kernel type | All | Switch between Gaussian, Boxcar, and Wavelet (Morlet) |

## Things to Try

1. **Low-pass filtering**: select the Gaussian kernel and drag position to the end to see the smoothed output of the noisy input.
2. **Kernel width**: widen the Gaussian kernel; noise drops, but the sine wave itself attenuates once the kernel spans full cycles.
3. **Frequency match**: set Wavelet Freq = Signal Freq → amplitude envelope approaches 1.0 (frequency detected).
4. **Frequency mismatch**: set Wavelet Freq = 8 Hz and Signal Freq = 4 Hz → envelope stays near 0.
5. **Cycles trade-off**: with two nearby signal frequencies, fewer cycles blurs them together while more cycles separates them.
6. **Gaussian link**: set Kernel Width to the value shown in the "→ eff. X ms" label, then switch kernel type to observe the identical Gaussian envelope.

## See Also

- [Signal Example: Composition](signal_example_composition.md): building signals from sine waves
- [Signal Example: Dot Product](signal_example_dotproduct.md): the dot-product frequency detector
- [Signal Example: Time-Frequency](signal_example_tf.md): running Morlet convolution across frequencies
- Cohen, M. X. (2014). *Analyzing Neural Time Series Data*. MIT Press, Chapters 11–12.

## Code

```julia
using EegFun
EegFun.signal_example_convolution()
```
