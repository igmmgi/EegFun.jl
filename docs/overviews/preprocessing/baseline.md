Baseline correction removes slow DC offsets and trial-to-trial voltage drift from continuous, epoched, or averaged ERP data by referencing amplitudes to a chosen baseline window or subtracting a linear trend.

## Methods

- `baseline` / `baseline!`: subtracts the mean voltage over a specified baseline interval (commonly -200 to 0 ms before stimulus onset) or at a single time point (e.g., `t = 0` or `t = 0.5`). This is the standard ERP approach when pre-stimulus activity is stable.
- `detrend` / `detrend!`: subtracts the least-squares linear trend (`type = :linear`) estimated across the full epoch/recording or within a pre-stimulus `interval_selection`. Useful when slow linear drifts distort single trials or ERPs.

## Methodological Considerations

Apply baseline correction after filtering and either prior to averaging or directly on averaged ERPs, keeping the chosen interval identical across conditions and participants and documenting it in the methods section.

Visually inspect the baseline window to confirm it is stable and free from carryover from the previous trial. Standard pre-stimulus baseline correction assumes neutral brain activity before `t = 0`, an assumption that can break down with very short inter-trial intervals, anticipatory motor or cognitive preparation, or sustained activity from preceding trials.
