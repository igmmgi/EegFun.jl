Channel-to-channel Pearson correlation heatmaps and sensor-layout overlays diagnose bad electrodes, salt-bridge artifacts, reference effects, and EOG spread across the scalp.

## Computing and Plotting Correlations

Compute the full channel-by-channel correlation matrix and inspect it as a symmetric heatmap (diagonal = 1.0, off-diagonals colored from low to high correlation):

```julia
cm = EegFun.correlation_matrix(dat)
EegFun.plot_correlation_heatmap(cm)
```

Restrict the matrix to a specific electrode subset:

```julia
cm = EegFun.correlation_matrix(dat, channel_selection = EegFun.channels([:Fp1, :Fp2, :C3, :C4]))
```

To assess eye-movement contamination across the scalp, correlate two separate channel sets (rows = EEG channels, columns = EOG channels):

```julia
cm = EegFun.correlation_matrix_dual_selection(
    dat,
    channel_selection1 = EegFun.channels(),              # All EEG
    channel_selection2 = EegFun.channels([:vEOG, :hEOG]) # EOG
)
```

Correlations can also be overlaid directly on the 2D sensor layout relative to a selected reference electrode, showing spatial falloff across the scalp.

## Interpreting Spatial Patterns

In clean recordings, adjacent electrodes correlate strongly (~0.7–0.9) due to volume conduction, with correlation decreasing smoothly with distance. Departures indicate specific issues:

- **Low correlation across all neighbors (<0.3)**: appears as a distinct low-correlation row and column; indicates a noisy or loose channel to interpolate or exclude.
- **Near-perfect correlation between adjacent electrodes (>0.99)**: indicates electrical bridging (e.g., excess gel connecting neighboring sensors), which generally requires attention during electrode setup.
- **High EEG–EOG correlation**: expected at frontal poles (`Fp1`, `Fp2`), and helpful for checking whether ocular activity propagates further posteriorly before applying ICA.
