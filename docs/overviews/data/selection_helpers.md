Target specific channels, time windows, epochs, and samples using EegFun's composable selection helpers.

## Predicate Generators

Selection helpers return predicate functions that you pass via keyword arguments to `subset()`, plotting routines, and analysis functions:

| Helper | Selection Target |
| --- | --- |
| `channels()` | Electrodes by `Symbol`, vector of names, or regular expression |
| `times()` | Time intervals by `(start, end)` in seconds |
| `epochs()` | Trials by index or range |
| `samples()` | Individual samples via custom predicates on metadata columns |

For example, `EegFun.channels(:Cz, :Pz)` returns a predicate that restricts an operation to those two electrodes:

```julia
# EegFun.channels(:Cz, :Pz) returns a function that selects those channels
EegFun.subset(erp, channel_selection = EegFun.channels(:Cz, :Pz))
```

## Composing Selections

Multiple selection helpers can be combined in a single call across subsetting, plotting, and analysis functions:

```julia
EegFun.subset(epochs[1],
    channel_selection = EegFun.channels(:Cz),
    epoch_selection = EegFun.epochs(1:3),
    interval_selection = EegFun.times(0.0, 0.5),
)
```
