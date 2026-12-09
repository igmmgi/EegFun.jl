# Signal Example (ICA 6): Inside the Black Box

Interactive visualization showing how ICA locates independent sources by treating unmixing as an optimization ("hill-climbing") problem over rotation angles.

> [!TIP]
> This is Part 6 of the ICA series. See [Part 5: Sphering](signal_example_ica_sphering.md) first for why the remaining search space is purely rotational.

## What the Algorithm Optimizes

ICA estimates an unmixing matrix by finding linear projections whose output distributions are maximally **non-Gaussian**. Applying the Central Limit Theorem in reverse:

- Mixed signals are closer to Gaussian (bell-shaped).
- Original independent sources are non-Gaussian (often sharply peaked, or super-Gaussian, with high kurtosis).

At each iteration, ICA rotates its unmixing weight vector, evaluates non-Gaussianity (kurtosis or negentropy), and steps in the direction that increases the objective.

## The Search Space (Objective Landscape)

This view drops the time axis to inspect the joint sample distribution directly:

1. **Search space (sphered data)**: plots $x_1(t)$ against $x_2(t)$ after sphering (whitening), which gives the distribution unit variance in every direction so ICA only needs to **rotate** the red projection vector $\mathbf{w}$ rather than also stretching or shearing it.
2. **Projected 1D histogram (top right)**: projects the 2D points onto $\mathbf{w}$. When $\mathbf{w}$ aligns with one of the distribution's arms, the histogram becomes sharply peaked.
3. **Objective landscape (bottom)**: evaluates kurtosis across every angle of $\mathbf{w}$ from 0° to 180°, plotting the resulting hill curve with a red marker at the current angle.

## Things to Try

1. **Manual search**: drag the **Angle** slider and track the red marker across the landscape. The projected histogram peaks sharply when the marker reaches a local maximum.
2. **Single gradient step**: set the angle to 15° and click **Step Algorithm** to see $\mathbf{w}$ rotate uphill via one gradient ascent update.
3. **Convergence**: click **Run to Convergence** to iterate gradient ascent until the slope reaches zero at a peak (an isolated source).

## Code

```julia
using EegFun
EegFun.signal_example_ica_optimization()
```
