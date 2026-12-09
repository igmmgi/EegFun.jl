Import European Data Format (`.edf`) recordings into `EegFun.ContinuousData` and run basic preprocessing and inspection.

## Format and Data Mapping

EDF stores continuous multi-channel biosignal recordings together with per-channel scaling, sampling rate, and optional annotations.

`EegFun.read_raw_data()` detects the `.edf` extension and loads the raw recording; `EegFun.create_eegfun_data()` converts it to a native `ContinuousData` structure. If no `.csv` layout file is supplied, `create_eegfun_data()` constructs a fallback layout from the channel labels in the file.

