# Signal Example: Sampling & Reconstruction

Interactive demonstration of the **Nyquist–Shannon sampling theorem**, showing how sampling rate determines whether a sine wave can be reconstructed accurately.

![Signal Example 1](../../../public/tutorials/signal_example_sampling.png)

## What It Shows

| Feature | Description |
|---------|-------------|
| Original signal | Underlying continuous sine wave at the chosen frequency |
| Sampled points | Discrete samples acquired at the chosen sampling rate |
| Linear reconstruction | Straight-line interpolation between adjacent samples |
| Sinc reconstruction | [Whittaker–Shannon](https://en.wikipedia.org/wiki/Whittaker%E2%80%93Shannon_interpolation_formula) ideal bandlimited interpolation |

**Linear reconstruction** connects adjacent samples with straight segments, which introduces amplitude and shape distortion whenever the sampling rate approaches the signal frequency.

**Sinc reconstruction** applies the [Whittaker–Shannon interpolation formula](https://en.wikipedia.org/wiki/Whittaker%E2%80%93Shannon_interpolation_formula) to reconstruct bandlimited signals exactly above the Nyquist limit.

When the sampling rate falls **below** twice the signal frequency, the original waveform cannot be recovered and appears at a lower false frequency (**aliasing**). Typical EEG amplifiers sample at 256–2048 Hz, well above the Nyquist limit for cortical signals of interest (usually < 100 Hz), preventing aliasing in combination with hardware anti-aliasing filters.

## Things to Try

- Start with a sampling rate well above Nyquist (e.g., 10× the signal frequency) and observe that linear and sinc reconstructions both match the original waveform.
- Reduce the sampling rate toward and below the Nyquist limit (2× the signal frequency) to observe reconstruction breakdown and **aliasing**.
- Enable both reconstructions simultaneously to compare linear vs. sinc interpolation just above the Nyquist limit.

## Controls

| Control | Range | Description |
|---------|-------|-------------|
| Duration | 1–10 s | Length of the displayed signal |
| Signal Frequency | 1–100 Hz | Frequency of the underlying sine wave |
| Phase Angle | −π to π | Phase offset of the sine wave |
| Sampling Rate | 1–300 Hz | Number of samples per second |
| Linear | toggle | Toggle linear interpolation overlay |
| Sinc | toggle | Toggle sinc reconstruction overlay |

## See Also

- Luck, S. J. (2014). *An Introduction to the Event-Related Potential Technique* (2nd ed.). MIT Press, Chapter 5 (Amplifying, Filtering, and Digitizing the Signal, Figure 5.7).
- [Sinc Interpolation for Signal Reconstruction (Wolfram Demonstrations)](https://demonstrations.wolfram.com/SincInterpolationForSignalReconstruction/)
- [Signal Example: Composition](signal_example_composition.md): multi-signal composition and filtering
- [Signal Example: Dot Product](signal_example_dotproduct.md): how the DFT detects frequencies

## Code

```julia
using EegFun
EegFun.signal_example_sampling()
```
