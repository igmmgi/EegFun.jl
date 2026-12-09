# Realignment

Realign stimulus-locked epochs so that `t = 0` shifts to a within-trial event trigger (such as a button press or saccade onset) for response-locked or event-locked ERP analysis.

## How Realignment Works

1. Each epoch's time vector is shifted so the first matching realignment trigger falls at `t = 0`.
2. Epochs that contain none of the requested realignment triggers are dropped.
3. Remaining epochs are cropped to their shared overlapping time interval.

## Functions

| Function | Purpose |
| --- | --- |
| `realign!(epochs, [201, 202])` | Realign epochs in place to matching trigger codes |
| `realign(epochs, [201, 202])` | Return a realigned copy |
| `realign(file_pattern, [201, 202])` | Batch-realign matching participant files in a directory |

For response-locked motor analyses, realignment fits directly into the sequence: extract stimulus-locked epochs → realign to response triggers → average → LRP → jackknife.


## Code Examples

::: details Show Code

```julia
# Demo: Response-Locked Realignment
# Shows how to realign stimulus-locked epochs to a different time point
# (e.g., response time) for response-locked ERP analysis.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

const DEMO_OUTPUT = "./tutorials/output/"
mkpath(DEMO_OUTPUT)

#######################################################################
# LOAD EPOCHED DATA
#######################################################################

# Load stimulus-locked epochs for a single participant
epochs = EegFun.read_data(EegFun.example_path("data/julia/epochs/example1_epochs.jld2"))

#######################################################################
# REALIGN EPOCHS (IN-MEMORY)
#######################################################################

# Realign epochs to response triggers (e.g., 201, 202). 
# This shifts the time axis of each epoch so that the response trigger becomes t=0,
# and drops epochs that do not contain any of these triggers.
EegFun.realign!(epochs, [201, 202])

# The time axis is now response-locked! Let's compute the ERP for condition 1.
response_locked_erp = EegFun.average_epochs(epochs[1])

# Plot the response-locked ERP
EegFun.plot_erp(response_locked_erp)

#######################################################################
# TRIGGER INTERVALS (REACTION TIMES)
#######################################################################

# We can also calculate the time interval between the stimulus and the response 
# (i.e. the reaction time) and append it as a column to the epoch data.
epochs_rt = EegFun.read_data(EegFun.example_path("data/julia/epochs/example1_epochs.jld2"))

# Calculate the interval between stimulus (e.g., 101) and response (e.g., 201)
EegFun.calculate_trigger_interval!(epochs_rt, [101], [201], column_name = :reaction_time)


#######################################################################
# BATCH REALIGNMENT (FROM DISK)
#######################################################################

# Realign all epoch files matching the pattern to response triggers
EegFun.realign("epochs", [201, 202], input_dir = EegFun.example_path("data/julia/epochs/"), output_dir = DEMO_OUTPUT)
```

:::

## See Also

- [API Reference](../../reference/index.md)
