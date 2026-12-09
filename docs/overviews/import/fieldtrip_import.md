Import FieldTrip `.mat` structures into `ContinuousData`, `EpochData`, or `ErpData` using `EegFun.read_fieldtrip()`.

## Data Mapping

FieldTrip exchanges processed EEG/MEG data as MATLAB `.mat` files, which EegFun parses via `MAT.jl`. `EegFun.read_fieldtrip()` inspects the structure, reconstructs the sampling rate and time axis, and maps each FieldTrip type to its EegFun equivalent:

- `raw` → `ContinuousData`
- `epochs` → `EpochData`
- `timelock` → `ErpData`

Because FieldTrip data structures do not bundle an EegFun layout, load and prepare the electrode layout first and pass it alongside the `.mat` file path to `read_fieldtrip()`. Inspect imported continuous or epoched recordings with `plot_databrowser()`, and averaged waveforms with `plot_erp()`.
