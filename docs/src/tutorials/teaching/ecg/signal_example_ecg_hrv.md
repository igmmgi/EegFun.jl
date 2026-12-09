# ECG: Heart Rate Variability (HRV) & Respiratory Sinus Arrhythmia Demo

Interactive Heart Rate Variability (HRV) simulator showing how respiration modulates beat-to-beat R–R intervals under relaxed (high HRV) versus stressed (low HRV) autonomic states.

## What It Shows

- **Respiratory Sinus Arrhythmia (RSA)**: heart rate accelerates during inhalation and decelerates during exhalation.
- **Autonomic flexibility**: large, flexible R–R oscillations at rest compared against rigid, low-variability rhythms under sympathetic activation.

## Code

```julia
using EegFun
using GLMakie

EegFun.signal_example_ecg_hrv()
```
