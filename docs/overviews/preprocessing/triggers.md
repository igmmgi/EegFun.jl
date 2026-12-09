Inspect event trigger counts, timing, and multi-event sequences in continuous EEG recordings to verify stimulus and response coding before epoch extraction.

## Trigger Utilities

| Function | Purpose |
| --- | --- |
| `trigger_count` | Tabulate raw and cleaned occurrences of each trigger code |
| `search_sequence` | Locate sample indices matching trigger patterns |
| `plot_trigger_overview` | Plot trigger frequency distribution |
| `plot_trigger_timing` | Plot trigger latencies and inter-event timing |

## Sequence Matching Patterns

`search_sequence` matches flexible trigger definitions:

- Single values: `1` finds every onset of trigger 1.
- Multi-trigger sequences: `[1, 2]` matches a cue followed by a target.
- Wildcards: `:any` matches any intervening trigger between specified codes.
- Ranges: `1:5` matches trigger codes 1 through 5.
- Alternatives (OR logic): `[[1, 2], [3, 4]]` matches either sequence.
