# Signal Example (ICA 3): Mixing & Unmixing

Interactive simulator of linear **signal mixing and ICA unmixing** with two sources and two electrodes.

## The Cocktail Party Problem

Consider two speakers in a room recorded by two microphones. Each microphone picks up *both* voices, weighted differently according to distance.

The same physics applies to scalp EEG:

- Cortical activity generates an ongoing electrical signal.
- Eye blinks generate large voltage deflections.
- Each scalp electrode records a weighted mixture of both sources.

Every recorded channel is a combination of brain activity and ocular artifact; the clean sources are never observed directly. **ICA** (Independent Component Analysis) estimates an unmixing matrix to separate those mixed recordings back into the original sources.

## What It Shows

| Column | Content |
| :--- | :--- |
| **Left ("What's really happening")** | The two true source signals: a brain oscillation and eye blink artifacts |
| **Middle ("What electrodes record")** | The mixed recordings, with the mixing equation shown in the title (e.g. `E1 = 1.00 × Brain + 0.50 × Blink`) |
| **Right ("What ICA recovers")** | The unmixed signals recovered by manual weights or ICA |

Below the waveforms, three panels display the **Matrix Equations**:

1. **Mixing M**: how sources `S` map onto electrodes `E` (`M × S = E`).
2. **Exact Inverse M⁻¹**: the exact inverse unmixing matrix.
3. **Your Weights / ICA Found**: the unmixing matrix currently applied.

## Things to Try

### Step 1: See the Problem

1. Set **Mix Amount** to 0.5. In the middle column, blink spikes now contaminate the brain electrode (`E1`), and brain oscillations appear in the blink electrode (`E2`).
2. Inspect the **Mixing M** panel, which displays the 2×2 weights governing how much each source projects onto each electrode.

### Step 2: Try Manual Subtraction

1. Adjust the **"Subtract E2 from E1"** slider to cancel blink contamination from electrode 1 using a scaled copy of electrode 2.
2. Watch **Shape Match** to see how close you can get to 100%.
3. Notice that even at 100% shape match, **Amplitude Match** can remain off because single-channel subtraction does not invert the full 2×2 mixing matrix.

### Step 3: Let ICA Invert the Mixing

1. Click **Unmix!** so ICA estimates the 2×2 unmixing matrix automatically.
2. Observe how the manual sliders jump to the weights ICA found.
3. Compare the **ICA Found Matrix** with **Exact Inverse M⁻¹**: ICA recovers the inverse mixing weights without ever observing the true sources.

## Controls

| Control | Range | Description |
| :--- | :--- | :--- |
| Mix Amount | 0–1 | Degree to which sources mix across electrodes |
| Brain Freq | 4–20 Hz | Frequency of the oscillatory brain signal |
| Blink Size | 0.5–5 | Amplitude of eye blink artifacts |
| Noise | 0–1 | Additive sensor noise |
| Subtract E2→E1 | 0–1.5 | Manual unmixing: subtract scaled `E2` from `E1` |
| Subtract E1→E2 | 0–1.5 | Manual unmixing: subtract scaled `E1` from `E2` |
| Unmix! | button | Run ICA to estimate optimal unmixing weights |
| Reset | button | Clear unmixing weights |

## Why Does ICA Work?

ICA relies on statistical independence: **brain oscillations and eye blinks are statistically independent**, meaning the amplitude of one provides no information about the other.

By the Central Limit Theorem, summing independent non-Gaussian sources yields a mixture that is *more* Gaussian than either source alone. ICA inverts this by finding the unmixing matrix that makes the output components *as non-Gaussian as possible*, which recovers statistically independent sources.

> [!TIP]
> Unmixing is **matrix inversion**; see [Part 4: 3 Sources & Scatter Geometry](signal_example_ica_geometry.md) for the geometric view.

## See Also

- [Part 1: Central Limit Theorem](signal_example_ica_clt.md): why mixing creates Gaussian distributions
- [Part 2: What Is a Mixture?](signal_example_ica_mixture.md): single-electrode mixing introduction
- [Part 4: 3 Sources & Scatter Geometry](signal_example_ica_geometry.md): rotation geometry, scatter plots, and kurtosis
- [Part 5: Sphering (Whitening)](signal_example_ica_sphering.md): why ICA optimization reduces to finding a rotation angle
- [Part 6: Inside the Black Box](signal_example_ica_optimization.md): how gradient ascent locates independent sources
- [ICA Demo](../../preprocessing/ica.md): full ICA workflow on real EEG data
- [Signal Example: Composition](../signal_processing/signal_example_composition.md): building complex waveforms from sine waves
- [EEGLAB: Running ICA](https://eeglab.org/tutorials/06_RejectArtifacts/RunICA.html): practical guide to ICA in EEGLAB
- [ICA for Dummies](https://arnauddelorme.com/ica_for_dummies/): Arnaud Delorme's introduction to ICA

## Code

```julia
using EegFun
EegFun.signal_example_ica_separation()
```
