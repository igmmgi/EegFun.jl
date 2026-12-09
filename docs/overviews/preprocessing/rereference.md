Re-referencing shifts the voltage reference across all electrodes by subtracting a chosen reference signal, altering absolute channel amplitudes, scalp topographies, and statistical comparisons to match the analysis convention rather than the acquisition reference.

## Common Reference Schemes

- Average reference (`:avg`): subtracts the mean across all electrodes at each sample, approximating a zero-mean scalp potential. Standard for high-density montages (64+ channels) and reference-independent topographies.
- Linked mastoids (e.g., `[:M1, :M2]`): references every channel to the mean of left and right mastoid electrodes, a common choice in ERP research.
- Single electrode (e.g., `:Cz`, `:Fz`, `:Fp1`, `:AF7`): subtracts one channel from all others, setting activity at the reference site itself to zero.

## Practical Notes

`rereference!` operates on `ContinuousData`, `EpochData`, and `ErpData`, and can be re-applied cleanly at any stage because EegFun tracks the active reference.

Interpolate or exclude bad channels **before** applying an average reference, because noisy electrodes contaminate the mean across the entire montage. Keep the reference scheme identical across all conditions and participants and report it in publications.
