Import Lab Streaming Layer Extensible Data Format (`.xdf`, `.xdfz`, `.xdf.gz`) recordings into `EegFun.ContinuousData`.

## Format and Data Mapping

XDF is the container format produced by LabRecorder (Lab Streaming Layer), storing synchronized multi-modal streams such as continuous EEG time series alongside marker streams.

`EegFun.read_raw_data()` detects `.xdf`, `.xdfz`, and `.xdf.gz` files and calls `read_xdf()` (with optional stream selection, clock synchronization, timestamp dejittering, and clock-reset handling). Passing the returned object to `EegFun.create_eegfun_data()` produces a native `ContinuousData` structure with EEG channels and aligned triggers.

