# Signal Example: Dot Product & Frequency Detection

Interactive simulator illustrating the core operation of the **Discrete Fourier Transform (DFT)**: multiplying a signal point-by-point with a test sinusoid and summing the products.

![Signal Example Dot Product](../../../public/tutorials/signal_example_dotproduct.png)

## What It Shows

| Row | Plot | Description |
|-----|------|-------------|
| 1 | Signal + Test sinusoid(s) | Input signal (blue) and sine test wave (red) overlaid; enabling **Complex** adds the cosine test wave (green) |
| 2 | Sine product | Pointwise product `signal × sine`, annotated with the dot product and frequency/phase match status |
| 3 | Cosine product | Pointwise product `signal × cosine` (shown when **Complex** is enabled) |

## Key Concept

The **dot product** measures similarity between two signals by multiplying them sample-by-sample and summing:

```math
\text{dot product} = \sum_t \, a[t] \cdot b[t]
```

The DFT probes how strongly frequency *f* appears in a signal by taking its dot product with a test sinusoid:

```math
\text{dot product} = \sum_t \, x[t] \cdot \sin(2\pi f t)
```

- **Frequency match, phase match** → product stays positive → large sum → large dot product.
- **Frequency mismatch** → product alternates positive and negative → cancels to near zero.
- **Phase mismatch (90°)** → product alternates symmetrically even at matching frequency → dot product ≈ 0.

### Why Complex?

A sine-only dot product is **phase-sensitive** and vanishes when the signal and test sinusoid are 90° out of phase. The DFT resolves this by computing two dot products (one with sine, one with cosine) and combining them into a phase-independent magnitude:

```math
\text{magnitude} = \sqrt{\text{sine\_dp}^2 + \text{cosine\_dp}^2}
```

The sine probe captures the in-phase component and the cosine probe captures the quadrature (90°-shifted) component, so their vector norm captures total energy at frequency *f* regardless of phase. Enable **Complex** and drag the Phase slider to observe constant magnitude across all phase angles.

## Controls

| Control | Range | Description |
|---------|-------|-------------|
| Signal Freq | 1–40 Hz | Frequency of the signal |
| Amplitude | 0.1–2 | Signal amplitude (dot product scales proportionally) |
| Phase (°) | 0–355° | Signal phase offset (try 90° at matching frequency) |
| Test Freq | 0.5–60 Hz | DFT probe frequency |
| Noise | 0–1 | Additive Gaussian noise |
| Complex | toggle | Add cosine probe for phase-independent magnitude |

## Things to Try

1. **Frequency match**: set Signal Freq = Test Freq = 10 Hz → product is all-positive and dot product ≈ amplitude.
2. **Frequency mismatch**: move Test Freq to 15 Hz → product alternates and dot product ≈ 0.
3. **Phase sensitivity**: set both frequencies to 10 Hz and drag Phase to 90° → dot product drops to ≈ 0 despite matching frequencies.
4. **Phase-invariant complex magnitude**: keep Phase at 90° and enable **Complex** → magnitude (purple) returns to ≈ amplitude and remains constant across any phase angle.
5. **Amplitude scaling**: raise Amplitude to 2 → dot product doubles because the test sinusoid has fixed unit amplitude (±1).
6. **Noise resilience**: add noise → pointwise products become noisy, but their sum remains large at the matching frequency because zero-mean noise averages down.

## See Also

- [Signal Example: Composition](signal_example_composition.md): building signals from sine waves
- [Signal Example: Convolution](signal_example_convolution.md): sliding the dot product across time
- Cohen, M. X. (2014). *Analyzing Neural Time Series Data*. MIT Press, Chapter 11.

## Code

```julia
using EegFun
EegFun.signal_example_dotproduct()
```
