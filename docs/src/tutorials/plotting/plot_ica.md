# Plot ICA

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
| `colormap` | `:RdBu` | Colormap for scalp maps |
| `colorbar_plot` | `true` | Show colorbars |


## Code Examples

::: details Show Code

```julia
# Demo: ICA Visualisation
# Shows how to visualise ICA component topographies, browse continuous data
# with ICA overlays in the databrowser, and inspect component activations
# (time courses) with the interactive component activation viewer.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
# LOAD DATA AND RUN ICA
#######################################################################

dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"))
EegFun.polar_to_cartesian_xy!(layout)
dat = EegFun.create_eegfun_data(dat, layout)

# highpass at 1 Hz for ICA (critical for good decomposition)
EegFun.highpass_filter!(dat, 1.0)

# average reference
EegFun.rereference!(dat, :avg)

# create additional Bool colum for v. extreme values
EegFun.is_extreme_value!(dat, 200)

# run ICA (excludinng the v. extreme samples)
ica = EegFun.run_ica(dat, sample_selection = EegFun.samples_not(:is_extreme_value_200))

#######################################################################
# BASIC TOPOGRAPHY GRID
#######################################################################

# plot all components in a grid
EegFun.plot_topography(ica, label_plot = false, point_plot = false)

#######################################################################
# SELECT SPECIFIC COMPONENTS
#######################################################################

# plot only the first 10 components
EegFun.plot_topography(ica, component_selection = EegFun.components(1:10))

#######################################################################
# CUSTOM GRID SIZE
#######################################################################

# control rows × columns layout
EegFun.plot_topography(ica, component_selection = EegFun.components(1:12), dims = (4, 3))

#######################################################################
# DISPLAY OPTIONS
#######################################################################

# shared colour scale across all components
EegFun.plot_topography(ica, component_selection = EegFun.components(1:10), use_global_scale = true)

# adjust colour map
EegFun.plot_topography(ica, component_selection = EegFun.components(1:6), colormap = :RdBu)

#######################################################################
# DATABROWSER WITH ICA
#######################################################################

# browse continuous data with ICA components overlaid
# (toggle individual components on/off for interactive artifact removal)
EegFun.plot_databrowser(dat, ica)

#######################################################################
# ICA COMPONENT ACTIVATION (TIME COURSES)
#######################################################################

# interactive viewer: topography + time-series for every component
EegFun.plot_ica_component_activation(dat, ica)

# show only the first 10 components
EegFun.plot_ica_component_activation(dat, ica, component_selection = EegFun.components(1:10))

# show specific components of interest
EegFun.plot_ica_component_activation(dat, ica, component_selection = EegFun.components([1, 2, 3, 4]))

#######################################################################
# ICA COMPONENT ACTIVATION WITH ARTIFACT LABELS
#######################################################################

# identify artifact components automatically
component_artifacts, _ = EegFun.identify_components(dat, ica, sample_selection = EegFun.samples_not(:is_extreme_value_200))

# activation viewer with artifact category checkboxes
# (components are labelled by type: EOG, ECG, line noise, channel noise)
EegFun.plot_ica_component_activation(dat, ica, artifacts = component_artifacts)
```

:::

## See Also

- [API Reference](../../reference/index.md)
