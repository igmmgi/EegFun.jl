Trigger inspection tools verify event codes, trial counts, and inter-trigger timing in continuous EEG recordings before epoching.

## Trigger Cleaning

By default, EegFun collapses consecutive duplicate trigger samples into single event onsets. For example, a raw hardware pulse sequence `0 0 1 1 0 0 2 2 2 0` becomes `0 0 1 0 0 0 2 0 0 0`, so sustained port states are counted once per event.

## Diagnostic Functions

- **`trigger_count`**: tabulates occurrence counts for every trigger code to catch missing, duplicate, or unexpected markers (both before and after constructing the EegFun data structure).
- **`plot_trigger_overview`**: plots color-coded trigger occurrences across the full recording timeline.
- **`plot_trigger_timing`**: plots inter-trigger intervals (ITIs) to check stimulus timing precision, jitter, and drift.

Pass `ignore_triggers` to exclude non-experimental markers (such as hardware status pulses or recording boundary codes) from overview and timing plots.
