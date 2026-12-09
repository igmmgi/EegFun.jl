# Signal Example (ICA 4): Blind Source Separation

Interactive demonstration of **Independent Component Analysis (ICA)** with 3 sources, rotation geometry, excess kurtosis readouts, and pairwise joint scatter plots.

> [!TIP]
> This is Part 4 of the ICA series. Start with [Part 2: What Is a Mixture?](signal_example_ica_mixture.md) or [Part 3: Mixing & Unmixing](signal_example_ica_separation.md) first.

## What It Shows

| Feature | Description |
|---------|-------------|
| True Sources (Row 1) | Three independent signals: S1 (oscillatory bursts, Gabor-shaped), S2 (blink artifacts), and S3 (muscle burst) |
| EEG Recordings (Row 2) | Mixed signals as recorded at electrodes, each a weighted combination of all three sources |
| Recovered Components (Row 3) | Unmixed signals via manual rotation sliders or Auto-ICA (Infomax) |
| Scatter Plots | Three pairwise joint distributions (S1 vs S2, S1 vs S3, S2 vs S3) |
| Excess Kurtosis | Computed live for true sources and recovered components |

### Reading the Scatter Plots

The pairwise joint distributions diagnose statistical independence directly:

- **Independent, non-Gaussian signals** → distinctive **cross or T-shape** aligned with the axes.
- **Mixed signals** → correlated **blob** combining multiple sources.
- **Correctly unmixed** → axis-aligned cross shape restored.

## Things to Try

1. Set all mixing angles > 0° and watch the scatter plots collapse from crosses into blobs.
2. Drag the unmixing sliders manually to match the mixing angles until the original sources reappear.
3. Reset unmixing angles to 0° and click **Infomax** to watch ICA recover the sources automatically.
4. Increase the **Noise** slider: Infomax still separates the components because the blink and muscle sources remain strongly non-Gaussian.
5. Compare manual rotation with Infomax, which estimates a general unmixing matrix rather than a pure rotation.
6. Try **Extended** Infomax, which accommodates both sub-Gaussian and super-Gaussian sources.

## Controls

| Control | Range | Description |
|---------|-------|-------------|
| Mix α (S1-S2) | 0–90° | Rotation angle blending S1 and S2 into the recordings |
| Mix β (S1-S3) | 0–90° | Rotation angle blending S1 and S3 into the recordings |
| Mix γ (S2-S3) | 0–90° | Rotation angle blending S2 and S3 into the recordings |
| Unmix φ (S1-S2) | 0–90° | Inverse rotation to recover S1/S2 (manual mode) |
| Unmix ψ (S1-S3) | 0–90° | Inverse rotation to recover S1/S3 (manual mode) |
| Unmix χ (S2-S3) | 0–90° | Inverse rotation to recover S2/S3 (manual mode) |
| Burst Freq | 1–20 Hz | Frequency of the oscillatory source (S1) |
| Noise | 0–1 | Additive Gaussian noise on all sources |
| Infomax | button | Run standard Infomax ICA (Bell & Sejnowski, 1995) |
| Extended | button | Run Extended Infomax (Lee et al., 1999) |

::: details Under the Hood: The Mathematics (click to expand)

### The Mixing Model

With N sources and N sensors, mixing is an N×N matrix multiplication. For 3 sources, we compose three pairwise 2D rotations (α, β, γ):

**Mixing**: R₂₃(γ) · R₁₃(β) · R₁₂(α) · S
**Unmixing**: R₁₂ᵀ(φ) · R₁₃ᵀ(ψ) · R₂₃ᵀ(χ) · M

When φ = α, ψ = β, and χ = γ, recovery is exact.

### Why Non-Gaussianity?

ICA exploits the **Central Limit Theorem in reverse**: mixtures of independent signals are *more Gaussian* than the original signals. Finding the unmixing matrix that maximizes non-Gaussianity (measured by kurtosis or negentropy) therefore recovers the independent sources.

- **Excess kurtosis = 0**: Gaussian distribution
- **Excess kurtosis > 0**: super-Gaussian (sharp peaks, heavy tails, such as blink spikes)
- **Excess kurtosis < 0**: sub-Gaussian (flat-topped distributions)

The Infomax algorithm (Bell & Sejnowski, 1995) used in EegFun maximizes the joint entropy of nonlinearly transformed outputs, which corresponds to maximizing non-Gaussianity.

:::

## See Also

- [Part 1: Central Limit Theorem](signal_example_ica_clt.md): why mixing creates Gaussian blobs
- [Part 2: What Is a Mixture?](signal_example_ica_mixture.md): single-electrode mixing introduction
- [Part 3: Mixing & Unmixing](signal_example_ica_separation.md): 2-source introduction to ICA
- [Part 5: Sphering (Whitening)](signal_example_ica_sphering.md): why ICA optimization reduces to finding a rotation angle
- [Part 6: Inside the Black Box](signal_example_ica_optimization.md): the optimization landscape and gradient ascent
- [ICA Demo](../../preprocessing/ica.md): full ICA workflow on real EEG data
- [EEGLAB: Running ICA](https://eeglab.org/tutorials/06_RejectArtifacts/RunICA.html): practical guide to ICA in EEGLAB
- [ICA for Dummies](https://arnauddelorme.com/ica_for_dummies/): Arnaud Delorme's introduction to ICA
- Bell, A. J., & Sejnowski, T. J. (1995). An information-maximization approach to blind separation. *Neural Computation*, *7*(6), 1129–1159.
- Hyvärinen, A., & Oja, E. (2000). Independent component analysis: algorithms and applications. *Neural Networks*, *13*(4–5), 411–430.

## Code

```julia
using EegFun
EegFun.signal_example_ica_geometry()
```
