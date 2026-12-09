Detect, inspect, repair, and reject artifacts across continuous and epoched EEG recordings, covering derived EOG channels, amplitude/step screening, automated z-score flagging, interactive verification, channel interpolation, and trial rejection.

## Artifact Handling Functions

| Function | Purpose |
| --- | --- |
| `channel_difference!` | Derive bipolar channels (e.g., vEOG, hEOG) |
| `detect_eog_onsets!` | Detect blink and saccade onsets in continuous data |
| `is_extreme_value!` | Flag samples exceeding an absolute voltage threshold |
| `is_step_value!` | Flag sudden voltage jumps between consecutive samples |
| `detect_bad_epochs_automatic` | Flag bad epochs using z-score and/or absolute voltage criteria |
| `detect_bad_epochs_interactive` | Visual grid review with optional pre-filled detections |
| `repair_artifacts` | Interpolate bad channels within flagged epochs |
| `reject_epochs` | Drop flagged epochs from the dataset |
| `plot_artifact_detection` | Plot detection summaries per condition |
| `plot_artifact_repair` | Compare original against repaired epochs |
| `plot_artifact_rejection` | Compare original against rejected epochs |

## Continuous-Data and EOG Screening

Derive vertical EOG (e.g., `Fp1`/`Fp2` minus `IO1`/`IO2`) and horizontal EOG (e.g., `F9` minus `F10`) with `channel_difference!`, detect blink and saccade onsets with `detect_eog_onsets!`, and mark affected intervals with `mark_epoch_intervals!`.

On continuous recordings, `is_extreme_value!` flags samples exceeding an absolute voltage threshold (e.g., ±100 μV) and `is_step_value!` catches abrupt voltage steps such as cable movement or disconnections. Both accept `channel_selection` and `sample_selection`; summarize counts with `n_extreme_value` and `n_step_value` (combined or per-channel via `mode = :separate`).

## Epoch Screening, Repair, and Rejection

`detect_bad_epochs_automatic` evaluates trials against two configurable criteria (set either to `0` to disable), with optional `channel_selection` (for example, frontal electrodes only):

- `z_criterion` (default `3.0`): rejects epochs exceeding this z-score threshold across `z_measures` (`[:variance, :max, :min, :abs, :range, :kurtosis]`).
- `abs_criterion` (default `100` μV): rejects epochs exceeding this absolute amplitude.

Inspect rejection rates with `unique_epochs`, `unique_channels`, `unique_rejections`, `get_rejected`, and `plot_artifact_detection`, or verify flagged trials manually in `detect_bad_epochs_interactive`. To resolve flagged epochs, either interpolate the affected channels per trial with `repair_artifacts` (`:neighbor_interpolation` or `:spherical_spline`) or remove the trials completely with `reject_epochs`, verifying the outcome with `plot_artifact_repair` and `plot_artifact_rejection`.
