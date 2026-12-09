Manual end-to-end preprocessing of raw BioSemi EEG data into cleaned ERPs, mirroring the step order used internally by `EegFun.preprocess`. Use this workflow as a blueprint for custom pipelines or to inspect intermediate states when debugging participant data. Both lightly preprocessed ("original") and fully cleaned ("good") ERPs are retained so you can compare the cumulative effect of cleaning.

## Phase 1: Setup and Initial Preprocessing

- Load raw BioSemi data and configure electrode layout coordinates and spatial neighbors.
- Mark epoch intervals for targeted artifact screening.
- Rereference to the average reference.
- Apply initial ERP filtering (0.1 Hz high-pass).
- Derive vertical and horizontal EOG channels (`vEOG`, `hEOG`).
- Extract lightly preprocessed ("original") epochs for before/after comparison.

## Phase 2: Continuous-Level Artifact Detection and Cleaning

- Compute channel summary statistics and joint probability scores.
- Flag extreme values at two thresholds (250 μV to exclude severe segments from ICA fitting, 75 μV for artifact rejection).
- Partition bad channels into EOG-related vs. non-EOG-related electrodes.
- Fit ICA on a separate 1 Hz high-pass filtered copy of the data, then identify and subtract artifact components from the 0.1 Hz dataset.
- Interpolate bad channels from spatial neighbors.
- Recalculate EOG channels after ICA subtraction and channel repair.

## Phase 3: Epoch-Level Cleaning and ERP Averaging

- Extract epochs from the cleaned continuous recording and apply baseline correction.
- Run two rounds of automatic epoch artifact detection, repairing isolated bad channels between rounds.
- Reject remaining contaminated epochs.
- Average clean epochs into final ("good") ERPs and compare waveforms against the Phase 1 originals.
