Import BrainVision recordings (`.vhdr`, `.eeg`, `.vmrk`) from Brain Products systems into `EegFun.ContinuousData`.

## File Triplet and Data Mapping

Brain Products amplifiers (BrainAmp, actiCHamp, LiveAmp) store each recording as three files in the same directory with matching base names:

```text
my_recording.vhdr
my_recording.eeg
my_recording.vmrk
```

- `.vhdr`: ASCII header containing channel metadata, sampling rate, and binary encoding (16-bit or 32-bit integer or float).
- `.eeg`: Binary EEG sample data.
- `.vmrk`: ASCII marker file with stimulus triggers, response markers, comments, and segment boundaries.

Passing the path to any of the three files to `EegFun.read_raw_data()` detects the format from the extension and loads the full triplet into an intermediate `BrainVisionData` object. `EegFun.create_eegfun_data()` then converts it to `ContinuousData`, importing all `.vmrk` markers for trigger inspection and epoch extraction.

## Electrode Layouts

BrainVision files do not embed 3D electrode coordinates. Load a matching layout and convert its polar coordinates to Cartesian before topographic plotting or spatial interpolation:

- Brain Products actiCap: `resources/layouts/acticap/`
- EasyCap: `resources/layouts/easycap/`
