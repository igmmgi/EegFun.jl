Artifact detection and diagnostic plotting isolate non-neural contamination, including physiological sources (eye blinks and movements, facial or neck EMG, cardiac ECG) and recording issues (loose or bridged electrodes, 50/60 Hz line noise, movement drift).

## Detection and Visual Inspection

EegFun combines three complementary checks:

- **Threshold criteria**: flag extreme amplitudes (e.g., ±100 μV) directly.
- **Statistical metrics**: flag outliers by z-scored variance, range, and kurtosis.
- **Visual review**: inspect flagged epochs in a grid to validate or refine automatic rejection criteria.

## Diagnostic Views

The plots below inspect artifact patterns at three levels:

- **Channel-wise views**: identify problematic electrodes, spatial distributions of noise, and correlations with EOG channels.
- **Epoch-wise views**: track trial-by-trial rejection counts, temporal clustering of artifacts across a session, and condition-specific attrition rates.
- **Rejection summaries**: quantify flagged data per condition and electrode to guide repair versus rejection decisions and report trial retention in methods sections.

## Repair vs. Rejection

Interpolate isolated bad channels when the rest of the epoch is clean so trial counts are preserved; reject epochs when contamination spans many channels. No post-hoc cleaning recovers severely degraded recordings, so careful electrode preparation and participant instruction during acquisition remain the primary defense against artifacts.
