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
