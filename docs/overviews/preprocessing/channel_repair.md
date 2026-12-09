Reconstruct noisy or poorly contacted electrodes with spatial interpolation (`repair_channels!`) using surrounding good channels, preserving a full montage for spatial analyses such as source localization.

## Interpolation Methods

- Neighbor interpolation (`method = :neighbor_interpolation`): computes a distance-weighted average of spatially adjacent electrodes. It is fast and well suited to isolated bad channels, and requires precomputed 3D neighbor relationships defined by a distance threshold.
- Spherical spline (`method = :spherical_spline`): fits spherical spline functions to model the scalp potential distribution across the head surface.

## When and How to Interpolate

Interpolate only when a small number of isolated channels show poor contact or localized noise while the rest of the montage is clean. Avoid repairing when many channels are corrupted, when bad electrodes form a contiguous spatial cluster, or when the whole recording is noisy; in those cases, rejecting the recording is safer.

Identify bad channels with channel quality metrics first, and interpolate before average re-referencing, averaging, or statistical analysis so bad electrodes do not contaminate the common average. Visually compare traces before and after repair to confirm that reconstructed channels behave consistently with their neighbors.
