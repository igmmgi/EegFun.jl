# Signal Example (ICA 5): Sphering (Whitening)

Interactive visualization of **sphering (whitening)**, the preprocessing transform applied before ICA rotation optimization.

> [!TIP]
> This is Part 5 of the ICA series. It links the correlated mixtures of Part 4 to the rotational optimization space of Part 6.

## The Problem

Raw EEG mixtures form correlated, unequally scaled, off-center distributions. Estimating an unconstrained unmixing matrix directly requires solving for centering, scaling, decorrelation, and rotation simultaneously.

## The Solution: Sphering

ICA algorithms first apply **sphering** (whitening) in three stages:

1. **Centering**: subtract the mean of each channel so the distribution is centered at `(0, 0)`.
2. **PCA rotation**: rotate the principal axes of covariance to align with the coordinate axes, removing pairwise correlation.
3. **Variance scaling (sphering)**: rescale each axis to unit variance so the covariance matrix becomes the identity matrix.

## Why Sphere First?

Once the data are uncorrelated with unit variance in every direction, any remaining linear unmixing transformation is an **orthogonal rotation**.

Dragging the **Morph** slider to `3.0` (Sphered) produces this isotropic space, setting up [Part 6: Inside the Black Box](signal_example_ica_optimization.md), where rotating a projection vector through the sphered distribution locates the independent components.

## Code

```julia
using EegFun
EegFun.signal_example_ica_sphering()
```

## See Also

- [Part 4: 3 Sources & Geometry](signal_example_ica_geometry.md): scatter plots and correlation blobs
- [Part 1: Central Limit Theorem](signal_example_ica_clt.md): why mixed blobs become Gaussian
- [Part 6: Inside the Black Box](signal_example_ica_optimization.md): gradient ascent rotation
