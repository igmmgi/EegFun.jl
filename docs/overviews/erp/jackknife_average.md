Jackknife averaging builds `N` leave-one-out grand averages from `N` participants (each omitting one participant), giving smooth waveforms suitable for onset and peak latency estimation when single-participant ERPs are too noisy.

## Functions and Statistical Adjustment

| Function | Purpose |
| --- | --- |
| `jackknife_average(erps)` | Single-condition leave-one-out averages from a vector of participant ERPs |
| `jackknife_average(file_pattern)` | Batch leave-one-out averaging across participant files on disk |

Because each subsample shares `N - 1` participants, variance across jackknife waveforms is compressed and test statistics must be rescaled accordingly: `t_corrected = t / (n − 1)`. A common sequence for motor latency testing is: compute LRP → jackknife average → measure onset latency → apply the `n - 1` correction to the t-test.

## Reference

Miller, Patterson, & Ulrich (1998). Jackknife-based method for measuring LRP onset latency differences. *Psychophysiology*, 35, 99–115.
