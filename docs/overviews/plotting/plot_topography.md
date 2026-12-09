`plot_topography` interpolates electrode potentials across a 2D scalp projection at a single latency or averaged over a time window, supporting continuous recordings, individual epochs, and averaged ERPs (including condition difference maps and multi-panel figures).

## Interpolation Methods

| Method | Description |
| --- | --- |
| `:thin_plate` | Thin-plate spline (default; smooth surface interpolation) |
| `:nearest` | Nearest neighbor (fastest, no smoothing) |
| `:shepard` | Inverse distance weighting |
| `:multiquadratic` | Radial basis function |
| `:spherical_spline` | Spherical spline accounting for head curvature (Perrin et al., 1989) |

> **Note**: All interpolation methods except `:spherical_spline` use [ScatteredInterpolation.jl](https://github.com/eljungsk/ScatteredInterpolation.jl); `:spherical_spline` uses a custom implementation based on Perrin et al. (1989).

## Data Types and Display Options

- **Data inputs**: averages over a specified time interval for `ContinuousData`, requires an epoch index and time window for `EpochData`, and plots directly at a latency or interval for `ErpData`.
- **Surface and styling**: adjust interpolation resolution (`gridscale`), colormap, fixed `colorrange`, head outline radius, electrode markers and channel labels (visibility, font sizes, colors), and per-panel colorbar visibility, orientation, and placement.
