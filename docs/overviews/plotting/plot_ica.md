`plot_topography(ica)` renders ICA component mixing weights as a grid of scalp topographies for screening stereotypic artifact maps (such as frontal blink and lateral eye-movement dipoles) and verifying component separation. Interactive views support keyboard shortcuts for rescaling the color range.

## Plotting Methods

| Call | Output | Use Case |
| --- | --- | --- |
| `plot_topography(ica)` | Grid of all component maps | Full decomposition overview |
| `plot_topography(ica, component_selection=...)` | Grid of selected components | Focused inspection by index or range |

## Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `component_selection` | `components()` | Components to display |
| `dims` | auto | Grid dimensions as `(rows, cols)` |
| `use_global_scale` | `false` | Share one color scale across all maps |
| `colormap` | `:coolwarm` | Colormap for scalp maps |
| `colorbar_plot` | `true` | Show colorbars |
