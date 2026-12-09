Import Functional Image Format (`.fif` / `.fiff`, MNE-Python) recordings into `EegFun.ContinuousData` and run basic preprocessing and inspection.

## Format and Data Mapping

FIF is the native recording format of Neuromag/Elekta systems and MNE-Python, storing continuous EEG/MEG time series, channel metadata, and stimulus/trigger channels.

`EegFun.read_raw_data()` detects `.fif` and `.fiff` files and loads the raw recording; `EegFun.create_eegfun_data()` converts it into `ContinuousData`. If no external `.csv` layout is provided, a fallback layout is built from the channel labels in the recording.

