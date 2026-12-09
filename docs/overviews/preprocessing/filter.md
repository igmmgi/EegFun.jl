Apply high-pass and low-pass temporal filters to remove slow baseline drifts and high-frequency noise (such as muscle activity and line-noise harmonics) outside the frequency band of interest.

## Filter Functions

| Function | Purpose | Typical Use |
| --- | --- | --- |
| `highpass_filter!` | Attenuate frequencies below cutoff | 0.1 Hz for ERP analysis; 1 Hz before ICA |
| `lowpass_filter!` | Attenuate frequencies above cutoff | 30–40 Hz for ERP analysis; anti-aliasing before resampling |
| `create_highpass_filter` | Build a high-pass filter object for inspection | Inspect magnitude and phase response |
| `create_lowpass_filter` | Build a low-pass filter object for inspection | Compare filter orders and methods |
| `plot_filter_response` | Plot filter frequency response | Verify roll-off and passband behaviour |

Both `highpass_filter!` and `lowpass_filter!` accept `channel_selection` to filter specific electrodes only.

## IIR vs. FIR

- IIR (default): Butterworth filter; fast with few parameters and well suited for routine preprocessing.
- FIR: windowed-sinc filter; linear phase, preferred when preserving exact waveform timing and phase relationships is critical.
