# Grand Average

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


## Code Examples

::: details Show Code

```julia
# Demo: Grand Average
# Shows how to compute grand averages across participants, both from
# in-memory ERP data and from saved JLD2 files on disk.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

const DEMO_OUTPUT = "./tutorials/output/"
mkpath(DEMO_OUTPUT)

#######################################################################
# LOAD MULTI-PARTICIPANT ERP DATA
#######################################################################

# Each file is one participant's averaged ERPs (saved by preprocess or average_epochs)
erps_p1 = EegFun.read_data(EegFun.example_path("data/julia/erps/example1_erps.jld2"))
erps_p2 = EegFun.read_data(EegFun.example_path("data/julia/erps/example2_erps.jld2"))
erps_p3 = EegFun.read_data(EegFun.example_path("data/julia/erps/example3_erps.jld2"))

# Flatten into a single list — one ErpData per participant per condition
all_erps = vcat(erps_p1, erps_p2, erps_p3)


#######################################################################
# GRAND AVERAGE (IN-MEMORY)
#######################################################################

# Average across participants for every condition found in the list
grand_avgs = EegFun.grand_average(all_erps)

# Only average specific conditions
grand_avgs_12 = EegFun.grand_average(all_erps, condition_selection = EegFun.conditions([1, 2]))


#######################################################################
# VISUALIZE
#######################################################################

# Plot grand average ERPs (use plot_erp_errorbar(all_erps; error_bars = :sem) for SE shading)
EegFun.plot_erp(grand_avgs, channel_selection = EegFun.channels([:Cz, :Pz]))

# Single condition
EegFun.plot_erp(grand_avgs, condition_selection = EegFun.conditions([1]), channel_selection = EegFun.channels(:Pz))


#######################################################################
# BATCH GRAND AVERAGE (FROM DISK)
#######################################################################

# Averages all JLD2 files whose name contains "erps" in the given directory.
# Saves the result to tutorials/output/grand_average_erps.jld2
EegFun.grand_average("erps", input_dir = EegFun.example_path("data/julia/erps/"), output_dir = DEMO_OUTPUT)

# With participant and condition filtering
EegFun.grand_average(
    "erps",
    input_dir = EegFun.example_path("data/julia/erps/"),
    participant_selection = EegFun.participants(1:10),
    condition_selection = EegFun.conditions([1, 2]),
    output_dir = DEMO_OUTPUT,
)


#######################################################################
# LOAD AND PLOT BATCH RESULT
#######################################################################

ga = EegFun.read_data(joinpath(DEMO_OUTPUT, "grand_average_erps.jld2"))
EegFun.plot_erp(ga, channel_selection = EegFun.channels([:Cz, :Pz]))
```

:::

## See Also

- [API Reference](../../reference/index.md)
