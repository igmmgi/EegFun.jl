# Plot Filter

Filter response plots display magnitude attenuation (in dB) and phase response across frequency so you can inspect cutoff accuracy, transition-band rolloff, passband ripple, and phase delay before filtering EEG data.

## Filter Types and Designs

- **High-pass** (typically 0.1–1 Hz): removes DC offsets and slow drifts while retaining slower ERP components.
- **Low-pass** (typically 30–40 Hz): attenuates high-frequency muscle/environmental noise or prevents aliasing before downsampling.
- **Band-pass**: combines high-pass and low-pass cutoffs to isolate a target frequency band.

Two filter families are supported:

- **IIR (Butterworth)**: steeper rolloff with low order and fast execution, but nonlinear phase when applied causally in a single pass.
- **FIR**: symmetric impulse response and linear phase (no phase distortion), at the cost of higher tap counts and longer transition responses.

## Plot Controls

Filter response plots support reference attenuation lines (e.g., `-3 dB`, `-6 dB`, `-12 dB`), adjustable frequency resolution (`n_points`), custom line colors and widths, and custom titles for comparing IIR vs. FIR designs or different cutoff frequencies (such as 1 Hz high-pass, 30 Hz IIR low-pass, and 40 Hz FIR low-pass) side by side.


## Code Examples

::: details Show Code

```julia
# Demo: Filter Visualization
# Shows filter frequency response and impulse response visualization.

using EegFun
using GLMakie

# Create lowpass IIR filter using create_filter
filter_info = EegFun.create_lowpass_filter(30.0, 256.0; filter_method = "iir")

# Plot filter response
EegFun.plot_filter_response(filter_info)

# Test with custom parameters
EegFun.plot_filter_response(
    filter_info,
    plot_title = "Custom Lowpass Filter Plot",
    color = :blue,
    linewidth = 3,
    reference_lines = [-3, -12, -24],
    reference_color = :red,
    n_points = 1000,
)

# Create highpass IIR filter using create_filter
filter_info = EegFun.create_highpass_filter(1.0, 256.0; filter_method = "iir")
EegFun.plot_filter_response(filter_info, plot_title = "High-pass Filter", color = :green)

# Create FIR filter using create_filter
filter_info = EegFun.create_lowpass_filter(40.0, 256.0; filter_method = "fir")
EegFun.plot_filter_response(filter_info, plot_title = "FIR Lowpass Filter", color = :purple)

# Test additional filter with separate plotting
filter_info = EegFun.create_highpass_filter(0.5, 256.0; filter_method = "iir")
EegFun.plot_filter_response(filter_info, plot_title = "High-pass Filter with Plot")
```

:::

## See Also

- [API Reference](../../reference/index.md)
