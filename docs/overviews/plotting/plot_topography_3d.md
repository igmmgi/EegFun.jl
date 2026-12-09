`plot_topography_3d` maps interpolated scalp potentials onto a 3D head mesh using spherical layout coordinates (`inc`, `azi`), rather than the planar `x2, y2` projection used by 2D `plot_topography`. Use `GLMakie` interactively to rotate, pan, and zoom the 3D scene.

## Options

- **Data selection**: select latencies or windows with `interval_selection = EegFun.times(t1, t2)` or sample predicates via `sample_selection`.
- **Camera orientation**: set initial viewing angles in degrees with `camera_azimuth` and `camera_elevation`.
- **Styling**: shares options with `plot_topography`, including `colormap`, `colorrange`, `colorbar_plot`, `point_plot`, `point_markersize`, `label_plot`, and `label_fontsize`.
- **Supported data types**: accepts `ContinuousData`, `EpochData` (specifying an epoch index), and `ErpData`.

