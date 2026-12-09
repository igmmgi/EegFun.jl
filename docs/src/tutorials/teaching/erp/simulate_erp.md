# Simulate ERP: Signal Averaging Demo

Interactive ERP simulator for teaching how trial averaging extracts time-locked brain responses from background EEG noise.

![Simulate ERP](../../../public/tutorials/simulate_erp.png)

## What It Shows

| Element | Description |
|---------|-------------|
| Grey lines | Individual simulated EEG trials with 1/f background noise |
| Blue line | Trial-average ERP, clarifying as more trials are added |
| Components | Up to 5 independent ERP components, each shaped as a single cosine lobe (the central peak of a cosine wave, masked to ±π/2) to produce a smooth, bell-like waveform |

**Core principle:** the signal-to-noise ratio (SNR) of the ERP average scales with √N, where N is the number of trials. Doubling the number of trials improves SNR by ~41%; halving the noise requires 4× as many trials.

The background noise uses a human-like 1/f EEG power spectrum rather than white noise, so individual trials resemble actual EEG epochs. This demo builds directly on [Signal Example 2](../signal_processing/signal_example_composition.md): the averaged ERP waveform sums multiple frequency components, now embedded in ongoing EEG noise.

## Things to Try

- Start with 1 trial and a single active component: the ERP equals the single trial.
- Add noise and increase trial count to watch the ERP emerge from background activity.
- Activate a second component at a different latency to see component superposition, and set one to a **negative amplitude** to model typical ERP polarities (negative N1, positive P3).
- Introduce **latency jitter** to see how trial-to-trial timing variability smears and attenuates the averaged peak (a frequent confound in real ERP experiments).
- Introduce **amplitude jitter** to see how variability in peak amplitude affects the single trials and average.

## Controls

Each component has its own row of controls in the right panel.

| Control | Range | Description |
|---------|-------|-------------|
| Number of Trials | 1–500 | Trials to average |
| Noise Amplitude | 0–20 | Background 1/f EEG noise level |
| Active toggle (×5) | on/off | Enable or disable each component |
| Freq (×5) | 0.1–5.0 Hz | Component shape (cosine frequency) |
| Amp (×5) | −10 to 10 μV | Peak amplitude (negative = typical N-wave polarity) |
| Latency (×5) | 0–1000 ms (steps: 10 ms) | Peak latency |
| Amp Jitter (×5) | 0–20 (Gaussian SD) | Trial-to-trial amplitude variability |
| Lat Jitter (×5) | 0–50 ms (Gaussian SD) | Trial-to-trial latency variability |

## See Also

- Luck, S. J. (2014). *An Introduction to the Event-Related Potential Technique* (2nd ed.). MIT Press, Chapter 8 (averaging and signal-to-noise ratio).
- [Signal Example: Sampling](../signal_processing/signal_example_sampling.md): Nyquist theorem and signal reconstruction
- [Signal Example: Composition](../signal_processing/signal_example_composition.md): signal composition and filtering
- [Simulate Decoding](../machine_learning/signal_example_decoding.md): multivariate pattern classification on synthetic EEG

## Code

```julia
using EegFun
EegFun.simulate_erp()
```
