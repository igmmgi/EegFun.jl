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
# CREATE / LOAD STIMULUS-LOCKED EPOCHED DATA WITH RESPONSE TRIGGERS
#######################################################################

# Create synthetic stimulus-locked epochs containing stimulus trigger 101 at t = 0
# and response trigger 201 (condition 1) or 202 (condition 2) at variable RTs (300–600 ms).
# For your own data, load saved epochs directly with:
# epochs = EegFun.read_data("/path/to/participant1_epochs.jld2")
function _make_demo_response_epochs(participant::Int)
    epochs = [
        EegFun.create_synthetic_epochs(participant, 1, "Left", 20; n_timepoints = 301, sample_rate = 250),
        EegFun.create_synthetic_epochs(participant, 2, "Right", 20; n_timepoints = 301, sample_rate = 250),
    ]
    for (cond_idx, ep) in enumerate(epochs)
        resp_code = cond_idx == 1 ? 201 : 202
        for (i, df) in enumerate(ep.data)
            df[!, :trigger] = zeros(Int, length(df.time))
            stim_idx = argmin(abs.(df.time))
            df[stim_idx, :trigger] = 101
            rt_s = 0.30 + 0.015 * ((i - 1) % 20)
            resp_idx = argmin(abs.(df.time .- rt_s))
            df[resp_idx, :trigger] = resp_code
        end
    end
    return epochs
end

epochs = _make_demo_response_epochs(1)

#######################################################################
# REALIGN EPOCHS (IN-MEMORY)
#######################################################################

# Realign epochs to response triggers (201, 202).
# This shifts the time axis of each epoch so that the response trigger becomes t = 0,
# and drops epochs that do not contain any of these triggers.
epochs_realigned = copy(epochs)
EegFun.realign!(epochs_realigned, [201, 202])

# The time axis is now response-locked! Let's compute the ERP for condition 1.
response_locked_erp = EegFun.average_epochs(epochs_realigned[1])

# Plot the response-locked ERP
EegFun.plot_erp(response_locked_erp)

#######################################################################
# TRIGGER INTERVALS (REACTION TIMES)
#######################################################################

# We can also calculate the time interval between the stimulus and the response
# (i.e. the reaction time) and append it as a column to the epoch data.
epochs_rt = copy(epochs)

# Calculate the interval between stimulus (101) and response (201 / 202)
EegFun.calculate_trigger_interval!(epochs_rt, [101], [201, 202], column_name = :reaction_time)


#######################################################################
# BATCH REALIGNMENT (FROM DISK)
#######################################################################

# Save example epoch files to disk and batch-realign them
batch_in = joinpath(DEMO_OUTPUT, "realign_input")
mkpath(batch_in)
for p = 1:2
    EegFun.save_data(joinpath(batch_in, "participant$(p)_epochs.jld2"), _make_demo_response_epochs(p); overwrite = true)
end

# Realign all epoch files matching the pattern to response triggers
EegFun.realign("epochs", [201, 202], input_dir = batch_in, output_dir = joinpath(DEMO_OUTPUT, "realigned"))
```

:::

## See Also

- [API Reference](../../reference/index.md)
