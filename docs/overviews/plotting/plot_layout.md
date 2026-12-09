Electrode layout plots inspect 2D projected `(x, y)`, 3D Cartesian `(x, y, z)`, and spherical `(incidence, azimuth)` sensor coordinates to verify montage labeling, highlight regions of interest (ROIs), and check interpolation neighborhoods before channel repair.

## Plotting Functions

- **`plot_layout_2d`**: top-down head schematic with configurable head outline (color, line width, radius), electrode markers (shape, size, color, visibility), channel labels (font size, color, position offsets), and one or more ROI highlight regions with custom borders and fills.
- **`plot_layout_3d`**: rotatable 3D spherical view of sensor geometry.

## Spatial Neighbors and Export

Spatial neighbors are computed from distance thresholds in either 2D projected or 3D spherical coordinates and can be overlaid interactively on the layout (hovering over an electrode highlights its neighbors) before exporting neighbor definitions for channel interpolation. Switch to `CairoMakie` to save montage schematics as vector figures.
