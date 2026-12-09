# Plot Layout

Electrode layout plots inspect 2D projected `(x, y)`, 3D Cartesian `(x, y, z)`, and spherical `(incidence, azimuth)` sensor coordinates to verify montage labeling, highlight regions of interest (ROIs), and check interpolation neighborhoods before channel repair.

## Plotting Functions

- **`plot_layout_2d`**: top-down head schematic with configurable head outline (color, line width, radius), electrode markers (shape, size, color, visibility), channel labels (font size, color, position offsets), and one or more ROI highlight regions with custom borders and fills.
- **`plot_layout_3d`**: rotatable 3D spherical view of sensor geometry.

## Spatial Neighbors and Export

Spatial neighbors are computed from distance thresholds in either 2D projected or 3D spherical coordinates and can be overlaid interactively on the layout (hovering over an electrode highlights its neighbors) before exporting neighbor definitions for channel interpolation. Switch to `CairoMakie` to save montage schematics as vector figures.


## Code Examples

::: details Show Code

```julia
# Demo: Layout Visualization
# Shows electrode layout plotting and manipulation.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

const DEMO_OUTPUT = "./tutorials/output/"
mkpath(DEMO_OUTPUT)

layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"));
EegFun.polar_to_cartesian_xy!(layout, preserve_radial_distance = true);

# basic plot
EegFun.plot_layout_2d(layout)

# some customisations
EegFun.plot_layout_2d(layout; head_color = :grey, head_linewidth = 5, head_radius = 1.5)
EegFun.plot_layout_2d(layout; point_plot = false, label_plot = false)
EegFun.plot_layout_2d(layout; point_marker = :x, point_markersize = 20)
EegFun.plot_layout_2d(layout; point_color = :red)

EegFun.plot_layout_2d(layout; label_fontsize = 20, label_color = :grey)

# Annotating plots with ROIs
result = EegFun.plot_layout_2d(layout)
EegFun.add_topo_rois!(result.axes[1], layout, [[:PO7, :PO3, :P1], [:PO8, :PO4, :P2]], roi_border_size = 0.05)
EegFun.add_topo_rois!(result.axes[1], layout, [[:PO7, :PO3, :P1], [:PO8, :PO4, :P2]], roi_border_size = 0.1)
EegFun.add_topo_rois!(
    result.axes[1],
    layout,
    [[:Fp1]],
    roi_border_size = 0.10,
    roi_fill = [true],
    roi_linecolor = [:black],
    roi_fillcolor = [:red],
    roi_fillalpha = [0.2],
)
EegFun.add_topo_rois!(
    result.axes[1],
    layout,
    [[:CPz, :C2, :FCz, :C1]],
    roi_border_size = 0.15,
    roi_linewidth = [5],
    roi_fill = [true],
    roi_linecolor = [:blue],
    roi_fillcolor = [:green],
    roi_fillalpha = [0.5],
)

# Plots with neighbors (hover mouse over channel to show neighbor connections)
EegFun.get_neighbors_xy!(layout, 0.5);
EegFun.plot_layout_2d(layout, neighbors = true)

# Print neighbors while 2D neighbors are still computed
# (the 3D coordinate conversion below clears cached neighbors)
EegFun.print_layout_neighbors(layout, joinpath(DEMO_OUTPUT, "electrode_neighbors_1.toml"))
EegFun.print_layout_neighbors(layout.neighbors, joinpath(DEMO_OUTPUT, "electrode_neighbors_2.toml"))

# 3D layout with neighbors
EegFun.get_neighbors_xyz!(layout, 0.5);
EegFun.plot_layout_3d(layout, neighbors = true)

# save a basic figure
# NB. for vector graphics, use CairoMakie
# save("topo_roi.png", result.fig)
```

:::

## See Also

- [API Reference](../../reference/index.md)
