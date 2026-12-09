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
