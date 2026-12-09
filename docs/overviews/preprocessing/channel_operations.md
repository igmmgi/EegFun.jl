Derive bipolar EOG or custom difference channels, average electrodes into region-of-interest (ROI) composites, and remove unwanted non-EEG channels from both data tables and layouts.

## Channel Manipulation Functions

| Function | Purpose | Common Use |
| --- | --- | --- |
| `channel_difference!` | Subtract one channel group from another | Derive vEOG (`Fp1`/`Fp2` minus `IO1`/`IO2`), hEOG (`F9` minus `F10`), or custom bipolar pairs |
| `calculate_eog_channels!` | Compute both vEOG and hEOG from an `EogConfig` | Single-call EOG setup |
| `channel_average!` | Average electrode groups into named composite columns | Frontal or parietal ROI means, or reducing a dataset to averaged channels |
| `channel_delete!` | Remove single or multiple channels from data and layout | Drop non-EEG channels (e.g., photodiode, external reference) |

Non-mutating variants (`channel_average`, `channel_delete`) are also available when you want to keep the original dataset unchanged.
