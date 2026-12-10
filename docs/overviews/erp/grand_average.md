Grand averaging pools individual participant ERPs across a cohort, either from `ErpData` objects already in memory or directly from saved `.jld2` files on disk.

## In-Memory and Batch Averaging

When participant ERPs are already loaded in memory, pass them as a flat collection:

```julia
using EegFun

# Create grand averages for all conditions found in the list
# results = [erp_p1, erp_p2, erp_p3]
grand_avgs = EegFun.grand_average(results)
```

For larger cohorts, point `grand_average` at a directory and filename pattern to discover participant files and group conditions directly from disk:

```julia
# Averages all JLD2 files in the folder that match the "erps" pattern
EegFun.grand_average("erps", input_dir = "derivatives/erp_analysis/")
```

## Internal Steps and Plotting

`grand_average` groups input ERPs by condition number, takes the intersection of channels present across all participants, averages channel voltages point-by-point across the cohort, and records the combined `n_epochs` in the output `ErpData` object.

Grand averages can be plotted with the same routines as single-participant ERPs:

```julia
# Plot grand average waveforms (use plot_erp_errorbar on individual participant ERPs for SE/CI shading)
EegFun.plot_erp(ga_results, legend_labels = ["Standard", "Target"])
```
