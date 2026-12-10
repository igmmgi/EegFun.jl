Electrode layouts map channel names to scalp coordinates required for topographic plotting, spherical spline interpolation, neighbor-based channel repair, and spatial cluster-based permutation tests.

## Coordinate Representations

Layout CSV files store raw polar coordinates (`inc` and `azi` angles in degrees), which EegFun converts on demand into Cartesian coordinates:

- 2D Cartesian (`x`, `y`) via `polar_to_cartesian_xy!`: used for scalp topoplots and 2D neighbor graphs.
- 3D Cartesian (`x`, `y`, `z`) via `polar_to_cartesian_xyz!`: used for spherical spline interpolation and 3D neighbor graphs.

## Spatial Neighbors and Layout Editing

`get_neighbors_xy!` (2D) and `get_neighbors_xyz!` (3D) compute electrode adjacency from a configurable distance threshold. Cluster-based permutation tests use these neighborhoods to form spatial clusters, and neighbor-based channel repair uses them to interpolate bad channels from nearby good electrodes.

Layouts can also be subsetted to specific channels, renamed, constructed from scratch for custom caps, and validated against dataset channel labels.
