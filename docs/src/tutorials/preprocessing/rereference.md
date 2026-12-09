# Rereference

Re-referencing shifts the voltage reference across all electrodes by subtracting a chosen reference signal, altering absolute channel amplitudes, scalp topographies, and statistical comparisons to match the analysis convention rather than the acquisition reference.

## Common Reference Schemes

- Average reference (`:avg`): subtracts the mean across all electrodes at each sample, approximating a zero-mean scalp potential. Standard for high-density montages (64+ channels) and reference-independent topographies.
- Linked mastoids (e.g., `[:M1, :M2]`): references every channel to the mean of left and right mastoid electrodes, a common choice in ERP research.
- Single electrode (e.g., `:Cz`, `:Fz`, `:Fp1`, `:AF7`): subtracts one channel from all others, setting activity at the reference site itself to zero.

## Practical Notes

`rereference!` operates on `ContinuousData`, `EpochData`, and `ErpData`, and can be re-applied cleanly at any stage because EegFun tracks the active reference.

Interpolate or exclude bad channels **before** applying an average reference, because noisy electrodes contaminate the mean across the entire montage. Keep the reference scheme identical across all conditions and participants and report it in publications.


## Code Examples

::: details Show Code

```julia
# Demo: Rereferencing
# Shows different rereferencing methods (average, linked mastoids, specific channel reference).

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

# read raw data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"));

# read and prepare layout file
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"));

# create EegFun data structure (EegFun.ContinuousData)
dat = EegFun.create_eegfun_data(dat, layout);

# Some minimal preprocessing (average reference and highpass filter)
EegFun.highpass_filter!(dat, 1)

# Rereference to :Fp1
EegFun.rereference!(dat, :Fp1)
dat.data

# Rereference to :AF7
EegFun.rereference!(dat, :AF7)
dat.data

# Rereference to :AF7
EegFun.rereference!(dat, [:Fp1, :AF7])
dat.data


# We can also see the influence of reference using the databrowser
EegFun.plot_databrowser(dat)


################################
# Epoching
################################

# Create some epoched data
epoch_cfg = [
    EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]]),
    EegFun.EpochCondition(name = "ExampleEpoch2", trigger_sequences = [[2]]),
]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-0.2, 1.0))  # -200 to 1000 ms

EegFun.rereference!(epochs, :Fp1)
EegFun.all_data(epochs[1]) # first condition
EegFun.all_data(epochs[2]) # second condition


################################
# ERPs
################################
# ERPs
erps = EegFun.average_epochs(epochs)

EegFun.rereference!(erps, :Fp1)
EegFun.all_data(erps[1])
EegFun.all_data(erps[2])

EegFun.rereference!(erps, :F1)
EegFun.all_data(erps[1])
EegFun.all_data(erps[2])
```

:::

## See Also

- [API Reference](../../reference/index.md)
