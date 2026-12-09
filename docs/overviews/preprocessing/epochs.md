Segment continuous EEG recordings into event-locked trials (`EpochData`) around experimental triggers or trigger sequences for single-trial inspection and ERP averaging.

## Defining Conditions and Extracting Epochs

After loading continuous data, attaching a layout, and applying continuous preprocessing (such as filtering and re-referencing), specify experimental conditions with `EpochCondition`. Each condition maps a name to one or more single triggers or multi-trigger sequences.

`extract_epochs()` cuts time-relative windows around each matching trigger onset (for example, -200 to +1000 ms) and returns a collection of `EpochData` objects, one per defined condition.
