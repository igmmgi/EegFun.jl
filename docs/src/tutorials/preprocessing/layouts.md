# Layouts & Neighbors

Electrode layouts map channel names to scalp coordinates required for topographic plotting, spherical spline interpolation, neighbor-based channel repair, and spatial cluster-based permutation tests.

## Coordinate Representations

Layout CSV files store raw polar coordinates (theta/radius pairs), which EegFun converts on demand into Cartesian coordinates:

- 2D Cartesian (`x`, `y`) via `polar_to_cartesian_xy!`: used for scalp topoplots and 2D neighbor graphs.
- 3D Cartesian (`x`, `y`, `z`) via `polar_to_cartesian_xyz!`: used for spherical spline interpolation and 3D neighbor graphs.

## Spatial Neighbors and Layout Editing

`get_neighbors_xy!` (2D) and `get_neighbors_xyz!` (3D) compute electrode adjacency from a configurable distance threshold. Cluster-based permutation tests use these neighborhoods to form spatial clusters, and neighbor-based channel repair uses them to interpolate bad channels from nearby good electrodes.

Layouts can also be subsetted to specific channels, renamed, constructed from scratch for custom caps, and validated against dataset channel labels.


## Code Examples

::: details Show Code

```julia
# Demo: Layout and Neighbor Management
# Shows how to load, inspect, modify, and manage electrode layouts
# and their spatial neighbor relationships.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
# LOADING AND INSPECTING LAYOUTS
#######################################################################

# Load a layout file (CSV with polar coordinates)
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"))
layout  # show summary

# Convert polar to Cartesian coordinates for 2D plotting
EegFun.polar_to_cartesian_xy!(layout)

# Convert to 3D Cartesian coordinates (for spherical spline interpolation)
EegFun.polar_to_cartesian_xyz!(layout)

# Check coordinate validity
EegFun.has_valid_coordinates(layout)


#######################################################################
# NEIGHBOR CALCULATION
#######################################################################

# Calculate 2D neighbors using a distance criterion (in arbitrary units)
EegFun.get_neighbors_xy!(layout, 0.5)
layout  # now shows neighbors

# Check how many neighbors each channel has
EegFun.average_number_of_neighbors(layout.neighbors)

# Print neighbors to screen
EegFun.print_layout_neighbors(layout)

# Save neighbors to a TOML file
# EegFun.print_layout_neighbors(layout, "my_neighbors.toml")

# Check if a specific channel has enough neighbors
EegFun.check_channel_neighbors([:Cz], layout)

# Clear and recalculate with a different criterion
EegFun.clear_neighbors!(layout)
EegFun.get_neighbors_xyz!(layout, 0.5)  # 3D neighbors


#######################################################################
# LAYOUT SUBSETTING
#######################################################################

# Subset layout to only include specific channels
layout_subset = EegFun.subset_layout(layout, channel_selection = EegFun.channels([:Fp1, :Fp2, :F3, :F4, :Fz, :Cz, :Pz]))
layout_subset  # 7 channels

# In-place subsetting (modifies the original)
layout_copy = copy(layout)
EegFun.subset_layout!(layout_copy, channel_selection = EegFun.channels([:Cz, :Pz, :Oz]))
layout_copy  # 3 channels


#######################################################################
# RENAMING CHANNELS
#######################################################################

# Rename a single channel (non-mutating)
layout_renamed = EegFun.rename_channel(layout, Dict(:Fp1 => :FP1_new))

# Rename in-place
layout_copy2 = copy(layout)
EegFun.rename_channel!(layout_copy2, Dict(:Fp2 => :FP2_new))


#######################################################################
# CUSTOM LAYOUTS
#######################################################################

# Create a custom layout from scratch (e.g., for non-standard montages)
custom_layout = EegFun.create_custom_layout([(0.0, 1.0), (1.0, 0.0), (0.0, -1.0), (-1.0, 0.0)], [:Ch1, :Ch2, :Ch3, :Ch4])
custom_layout

# Validate a layout has required structure
EegFun.validate_layout(layout)
```

:::

## See Also

- [API Reference](../../reference/index.md)
