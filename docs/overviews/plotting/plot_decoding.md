`plot_decoding` plots multivariate pattern analysis (MVPA) classification accuracy over time, with error shading across cross-validation folds or participants, styling options for colors, line width, and titles, and optional significance markers from `test_against_chance`.

## Plotting Methods

| Call | Output | Use Case |
| --- | --- | --- |
| `plot_decoding(decoded)` | Single-subject accuracy time course | Individual inspection |
| `plot_decoding(decoded_list)` | Multi-subject subplot grid | Comparing individual participants |
| `plot_decoding(decoded, stats)` | Accuracy time course with significance overlay | Group-level or publication figures |
