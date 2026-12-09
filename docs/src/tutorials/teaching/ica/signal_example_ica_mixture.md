# Signal Example (ICA 2): What Is a Mixture?

It is easy to treat a scalp channel (such as `Fz` or `Oz`) as a direct readout of one underlying cortical area. Because electrical potentials conduct and smear across brain tissue, skull, and scalp, every electrode records a **linear mixture** of multiple sources rather than a single isolated generator.

> [!TIP]
> This is Part 2 of the ICA sequence. It illustrates why source separation is needed for scalp EEG.

## The Forward Problem

The simulator combines two distinct underlying components:

1. **Source 1**: a rhythmic brain oscillation (alpha/spindle bursts).
2. **Source 2**: a large blink artifact.

Sweeping the **Mix Balance** slider moves continuously from 100% brain oscillation, through a 50/50 mixture, to 100% blink artifact. This demonstrates how a scalp sensor weights and sums potentials according to source geometry and tissue conductivity, which is the forward mixing process that ICA inverts.

## Code

```julia
using EegFun
EegFun.signal_example_ica_mixture()
```

## See Also

- [Part 1: Central Limit Theorem](signal_example_ica_clt.md): why mixing creates Gaussian distributions
- [Part 3: Mixing & Unmixing](signal_example_ica_separation.md): two electrodes, mixing matrices, and the ICA algorithm
- [Part 4: 3 Sources & Scatter Geometry](signal_example_ica_geometry.md): rotation geometry, scatter plots, and kurtosis
- [Part 5: Sphering (Whitening)](signal_example_ica_sphering.md): why ICA optimization reduces to finding a rotation angle
- [Part 6: Inside the Black Box](signal_example_ica_optimization.md): how gradient ascent optimizes the unmixing weights
