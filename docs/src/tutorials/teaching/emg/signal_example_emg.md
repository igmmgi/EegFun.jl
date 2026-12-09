# Surface EMG: Muscle Activation & Processing Cascade Demo

Interactive surface electromyography (sEMG) simulator illustrating motor-unit superposition and the 4-stage processing pipeline: **Raw → Rectify → Filter (RMS) → Integrate**.

## What It Shows

1. **Raw Surface EMG [μV]**: zero-mean stochastic interference pattern formed by asynchronous motor-unit action potential trains.
2. **Full-Wave Rectification [μV]**: absolute value $|V(t)|$ preserving signal energy.
3. **Linear / RMS Envelope [μV]**: sliding-window smoothing illustrating the trade-off between temporal resolution and variance.
4. **Integrated EMG [μV·s]**: cumulative muscle activation across the contraction burst.

## Code

```julia
using EegFun
using GLMakie

EegFun.signal_example_emg()
```
