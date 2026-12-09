# Mirror

Mirror padding extends the start and/or end of epoched or ERP time series by reflecting samples across segment boundaries, avoiding edge discontinuities during filtering or time-frequency decomposition.

```text
Original:     [A B C D E]
Pre-padding:  [E D C B A | A B C D E]
Post-padding: [A B C D E | E D C B A]
Both:         [E D C B A | A B C D E | E D C B A]
```

## Padding Modes

`mirror()` supports three modes for both `EpochData` and `ErpData`:

| Mode | Behaviour |
| --- | --- |
| `:pre` | Reflect samples before the start of the segment |
| `:post` | Reflect samples after the end of the segment |
| `:both` | Reflect samples at both ends |

## Filtering and Spectral Analysis

Boundary discontinuities cause high-pass filters and wavelet/spectral transforms to ring inward from epoch edges, and can introduce transients between concatenated epochs. Padding with `mirror()` before filtering or time-frequency analysis pushes those transients into the reflected margins, which are then trimmed away after processing to keep the original interval clean.


## Code Examples

::: details Show Code

```julia
# Demo: Mirror Padding
# Shows how to pad epoch and ERP data with mirrored edges (:pre, :post, :both)
# to reduce edge artifacts when filtering.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

# read raw data
dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"));

# read and prepare layout file
layout = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi72.csv"));
EegFun.polar_to_cartesian_xy!(layout)

# create EegFun data structure (EegFun.ContinuousData)
dat = EegFun.create_eegfun_data(dat, layout);

# Some minimal preprocessing (average reference and highpass filter)
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 0.1)

# Create some epoched data
epoch_cfg = [EegFun.EpochCondition(name = "ExampleEpoch1", trigger_sequences = [[1]])]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-0.2, 1.0))  # -200 to 1000 ms

EegFun.plot_epochs(epochs, channel_selection = EegFun.channels([:Fp1]))

epochs_new = EegFun.mirror(epochs, :pre)
EegFun.plot_epochs(epochs_new, channel_selection = EegFun.channels([:Fp1]))

epochs_new = EegFun.mirror(epochs, :post)
EegFun.plot_epochs(epochs_new, channel_selection = EegFun.channels([:Fp1]))

epochs_new = EegFun.mirror(epochs, :both)
EegFun.plot_epochs(epochs_new, channel_selection = EegFun.channels([:Fp1]))

# ERPs
erps = EegFun.average_epochs(epochs)

EegFun.plot_erp(erps, channel_selection = EegFun.channels([:Fp1]))

erps_new = EegFun.mirror(erps, :pre)
EegFun.plot_erp(erps_new, channel_selection = EegFun.channels([:Fp1]))

erps_new = EegFun.mirror(erps, :post)
EegFun.plot_erp(erps_new, channel_selection = EegFun.channels([:Fp1]))

erps_new = EegFun.mirror(erps, :both)
EegFun.plot_erp(erps_new, channel_selection = EegFun.channels([:Fp1]))
```

:::

## See Also

- [API Reference](../../reference/index.md)
