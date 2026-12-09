The Lateralised Readiness Potential (LRP) isolates lateralised motor preparation by contrasting EEG activity contralateral versus ipsilateral to the responding hand, cancelling symmetric non-motor potentials.

## Formula

For any homologous left/right channel pair (such as `C3`/`C4`), the LRP is:

```text
LRP_C3 = 0.5 × ((C3_right − C4_right) + (C4_left − C3_left))
```

where "left" and "right" denote the responding hand.

## Functions and Channel Pairing

| Function | Purpose |
| --- | --- |
| `lrp(erp_left, erp_right)` | Single-participant LRP from left- and right-hand ERP conditions |
| `lrp(file_pattern, pairs)` | Batch LRP across participant files for specified condition pairs |

By default, `lrp` automatically detects all homologous odd/even electrode pairs (e.g., `C3`/`C4`, `CP1`/`CP2`). Pass `channel_selection` to restrict calculation to specific pairs, and plot the resulting waveforms with `plot_erp`.
