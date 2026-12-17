Independent Component Analysis (ICA) separates multi-channel EEG into statistically independent sources (`Components = Unmixing × Recorded EEG`), isolating ocular, cardiac, muscular, and line-noise artifacts from neural activity so artifactual components can be subtracted without discarding entire trials.

## Decomposition and Artifact Removal Steps

1. Preprocess continuous data before fitting ICA: apply a high-pass filter (≥1 Hz recommended to remove slow drifts), flag and exclude extreme amplitude excursions, remove or repair bad channels, and derive vEOG/hEOG channels to aid component identification.
2. Run `run_ica()` on continuous or concatenated epoched data while excluding extreme artifact segments. EegFun provides `:infomax` (default; fast and tuned for super-Gaussian sources such as most artifacts), `:infomax_extended` (models both super- and sub-Gaussian sources), `:picard` / `:picard_extended` (faster quasi-Newton convergence), and `:amica` (adaptive mixture ICA). Subsampling to 20–50% of samples can speed up decomposition on long recordings.
3. Flag candidate artifact components automatically with `identify_components()`, or target individual artifact classes with `identify_eog_components()`, `identify_ecg_components()`, `identify_line_noise_components()`, and `identify_channel_noise_components()` (with `identify_spatial_kurtosis_components()` also available as a standalone spatial-kurtosis diagnostic).
4. Inspect components visually using `plot_topography()` (scalp maps), `plot_ica_component_activation()` (time courses), `plot_ica_component_spectrum()` (power spectra), and `plot_databrowser()` (interactive overlay).
5. Subtract confirmed artifact components with `EegFun.subtract_ica_components!`. Use `EegFun.add_ica_components!` to restore components when validating before/after reconstruction quality.

## Component Signatures

| Source | Spatial Map | Time Course and Spectrum |
| --- | --- | --- |
| EOG (eye) | Strong frontal loading (blinks) or lateral frontal dipolarity (saccades) | Correlates with EOG channels; power concentrated below 5 Hz |
| ECG (heartbeat) | Localized or bilateral temporal | Regular ~60–100 bpm pulses; spectral peak at heart rate |
| Line noise | Diffuse or concentrated on noisy electrodes | Sharp peak at 50 or 60 Hz and harmonics |
| Muscle (EMG) | Temporal or frontal scalp edges | Brief high-frequency bursts (>20 Hz) |
| Brain | Dipolar scalp projections (e.g., posterior alpha, central mu) | ~10 Hz alpha (eyes-closed modulation), ~10 Hz mu (motor-related), or task-modulated responses |

## Practical Requirements and Limits

ICA works best on recordings with at least 30 channels and several minutes of clean data after ≥1 Hz high-pass filtering. Treat automated artifact labels as a screening step rather than a final decision: inspect topographies and activations manually, keep ambiguous components rather than risking neural signal loss, record which components were removed, and compare raw against cleaned traces.

Avoid ICA on very short or low-density recordings (<30 channels or <1 minute). Use spatial interpolation for bridged or poor-contact electrodes, and simple trial rejection when only a small fraction of epochs is contaminated.
