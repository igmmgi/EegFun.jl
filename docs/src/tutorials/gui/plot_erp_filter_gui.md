# Plot ERP Filter GUI

`plot_erp_filter_gui` opens an interactive window for inspecting how lowpass and highpass filter settings affect ERP waveforms in real time. Use it to test cutoff frequencies, filter orders, and IIR vs. FIR filtering before committing to preprocessing parameters, or to illustrate filter distortions (such as phase shifts and ringing) when teaching.

## Controls

| Control | Function |
| --- | --- |
| Lowpass / Highpass toggles | Enable each filter independently |
| Cutoff sliders | Adjust cutoff frequencies in real time |
| Order / FIR tap readout | Adjust IIR filter steepness or inspect live FIR tap count and group delay |
| Method & Function menus | Compare Butterworth IIR vs. FIR Hamming across two-pass `filtfilt`, MNE/EEGLAB-style one-pass zero-phase FIR (`filt_zerophase`), and causal one-pass `filt` |
| Mirror toggle | Enable mirror padding to reduce edge artifacts |
| Multi-condition view | Compare filter effects across conditions side by side |

The examples below open the GUI for a single ERP, focus on a specific channel, and compare filter settings across multiple conditions.


## Code Examples

::: details Show Code

```julia
# Demo: ERP Filter GUI
# Shows how to launch the interactive filter exploration GUI to compare
# IIR (Butterworth) and FIR filter settings on ERP and continuous waveforms.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# gui = EegFun.plot_erp_filter_gui("/path/to/participant_1_erps.jld2")

using EegFun
using GLMakie

#######################################################################
# 1. QUICK DEMO (BUNDLED ERP DATA)
#######################################################################

# Controls to test:
# - Channel dropdown, Filter Method (Butterworth IIR vs FIR Hamming)
# - Filter Function: filtfilt (2-pass zero-phase), filt_zerophase (1-pass FIR, MNE/EEGLAB style), filt (1-pass causal)
# - Mirror padding toggle, Low-pass & High-pass enable toggles, Cutoff & Order sliders (plus live FIR tap/delay readout)
gui = EegFun.plot_erp_filter_gui()

#######################################################################
# 2. MULTI-CONDITION ERP & SPECIFIC CHANNEL
#######################################################################

erps = EegFun.read_data(EegFun.example_path("data/julia/erps/example1_erps.jld2"))
# gui = EegFun.plot_erp_filter_gui(erps, channel = :Pz)

#######################################################################
# 3. CONTINUOUS DATA FILTER EXPLORATION
#######################################################################

# raw = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
# dat = EegFun.create_eegfun_data(raw)
# EegFun.rereference!(dat, :avg)
# gui = EegFun.plot_erp_filter_gui(dat, channel = :Cz)

# Keep window open when run as a script from terminal
if !isinteractive() && !isnothing(gui.screen)
    wait(gui.screen)
end
```

:::

## See Also

- [API Reference](../../reference/index.md)
