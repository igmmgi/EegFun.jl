# Signal Example (ICA 1): Central Limit Theorem (CLT)

How does an ICA algorithm know mathematically when it has unmixed a recording? The criterion rests on the Central Limit Theorem (CLT).

> [!TIP]
> This demo connects the concept of linear signal mixtures to the objective function ICA uses to separate them.

## The Central Limit Theorem in EEG

The Central Limit Theorem (CLT) states that summing independent random variables produces a distribution that is **more Gaussian** (closer to a normal bell curve) than any individual variable.

Physiological sources (such as eye blinks, cardiac pulses, or structured alpha bursts) are typically non-Gaussian: sharply peaked with heavy tails (super-Gaussian) or flat-topped (sub-Gaussian). Because each scalp electrode records a volume-conducted sum of many independent cortical, ocular, and muscular generators, the mixed scalp signal approaches a Gaussian distribution.

## The Core Logic of ICA

ICA applies the Central Limit Theorem in reverse: **mixtures tend toward Gaussianity, whereas underlying sources are non-Gaussian.**

To recover an independent source, ICA searches for linear projections whose output distributions depart maximally from a Gaussian bell curve (maximizing non-Gaussianity via kurtosis or negentropy).

## Interactive Sandbox

This simulator illustrates the Central Limit Theorem directly:

- Starting from a single uniform distribution (sub-Gaussian, excess kurtosis = −1.20), the slider sums additional independent uniform variables.
- Summing 2 uniform variables yields a triangular distribution.
- Summing 5 or more rapidly approaches a smooth Gaussian bell curve (excess kurtosis approaching 0.0).

## Code

```julia
using EegFun
EegFun.signal_example_ica_clt()
```
