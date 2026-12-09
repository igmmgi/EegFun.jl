Import BioSemi `.bdf` recordings into `EegFun.ContinuousData` and attach an electrode layout for preprocessing and visualization.

## Format and Data Mapping

BioSemi ActiveTwo and ActiveOne systems store recordings in BDF (BioSemi Data Format), a 24-bit variant of EDF containing continuous raw EEG time series, sampling rate and channel metadata, and a dedicated Status channel (last channel) carrying binary-encoded triggers.

Importing takes two steps: `EegFun.read_raw_data()` detects the `.bdf` extension and returns an intermediate `BiosemiData` object, and `EegFun.create_eegfun_data()` combines it with an electrode layout to produce a native `ContinuousData` structure.

## Electrode Layouts

BioSemi `.bdf` files do not embed electrode coordinates, so you must load a layout matching your cap configuration and convert its polar coordinates to Cartesian for plotting (`read_layout()` and `polar_to_cartesian_xy!()`). Standard BioSemi layouts are bundled under `resources/layouts/biosemi/`:

- `biosemi16.csv`
- `biosemi32.csv`
- `biosemi64.csv`
- `biosemi72.csv` (64 scalp + 8 external channels)
- `biosemi128.csv`

## Triggers

Triggers are encoded as binary bits in the Status channel and extracted automatically during import. Once converted to `ContinuousData`, they are ready for inspection with `trigger_count()` and event-locked epoch extraction.
