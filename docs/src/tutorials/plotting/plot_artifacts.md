# Plot Artifacts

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


## Code Examples

::: details Show Code

```julia
# Demo: Artifact Detection Visualization
# Shows plots for visualizing artifact detection and rejection.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

# read raw data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"));
dat = EegFun.create_eegfun_data(dat)

# minimal preprocessing
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 1)

# extract epochs
epoch_cfg = EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]])
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-2, 4))

# Artifacts
artifacts = EegFun.detect_bad_epochs_automatic(epochs)

# Plot artifacts
EegFun.plot_artifact_detection(epochs, artifacts)

# Or with custom criteria
artifacts = EegFun.detect_bad_epochs_automatic(epochs, abs_criterion = 100, z_criterion = 0)
EegFun.plot_artifact_detection(epochs, artifacts)

artifacts = EegFun.detect_bad_epochs_automatic(epochs, abs_criterion = 0, z_criterion = 3)
EegFun.plot_artifact_detection(epochs, artifacts)

# extract multiple epochs
epoch_cfg = [
    EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]]),
    EegFun.EpochCondition(name = "ExampleEpoch2", trigger_sequences = [[2]]),
]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-2, 4))

# Artifacts
artifacts = EegFun.detect_bad_epochs_automatic(epochs)

# Plot artifacts
EegFun.plot_artifact_detection(epochs, artifacts)
EegFun.plot_artifact_detection(epochs[1], artifacts[1])


# Interactive artifact detection (operates on a single condition's EpochData)
EegFun.detect_bad_epochs_interactive(epochs[1], dims = (4, 4))

# Or combine with automatic artifact detection
artifacts = EegFun.detect_bad_epochs_automatic(epochs)
EegFun.detect_bad_epochs_interactive(epochs[1], artifact_info = artifacts[1], dims = (4, 4))

# Or customize the colormap
EegFun.detect_bad_epochs_interactive(epochs[1], artifact_info = artifacts[1], dims = (4, 4), colormap = :GnBu)
```

:::

## See Also

- [API Reference](../../reference/index.md)
