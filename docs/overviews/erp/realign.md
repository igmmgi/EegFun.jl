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
