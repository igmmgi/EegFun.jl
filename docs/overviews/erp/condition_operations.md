Pool epoch conditions before averaging, subtract ERP condition pairs to form difference waves, and collapse multiple ERP conditions into combined averages across single participants or directories of `.jld2` files.

## Condition Operations

| Function | Input | Purpose |
| --- | --- | --- |
| `condition_combine` | `EpochData` | Merge epoch conditions into new groups before averaging (e.g., pooling "Go left" and "Go right" into "Go") |
| `condition_difference` | `ErpData` | Subtract condition pairs such as `[(1, 2), (3, 4)]` to create difference waves (e.g., target minus standard, congruent minus incongruent) |
| `condition_average` | `ErpData` | Average multiple ERP conditions such as `[[1, 2], [3, 4]]` or `[[1, 2, 3, 4]]` to collapse across irrelevant factors |

## Scope and Batch Processing

`condition_combine` runs on trial-level epochs prior to averaging, whereas `condition_difference` and `condition_average` run on averaged ERPs. All three functions also have batch methods that process all matching `.jld2` files in a directory, fitting naturally into a group pipeline: preprocess → combine conditions → average → difference or average waves → grand average.
