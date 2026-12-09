Joint probability screening flags outlier channels by evaluating how probable each electrode's amplitude distribution is relative to the rest of the montage, catching distributional anomalies that univariate checks (variance or kurtosis alone) can miss.

## How It Works

Each channel's probability density is estimated and compared against the joint distribution across all channels. Channels whose distributions depart sharply from the rest of the array receive low joint probability scores, which can be plotted per electrode alongside variance and kurtosis metrics to document objective channel-exclusion criteria.

## Interpreting Scores and Thresholds

- **Isolated low-probability electrodes**: candidate bad channels caused by loose contact, transient pops, or local noise.
- **Uniform probabilities across channels**: consistent recording quality without clear univariate or distributional outliers.
- **Spatial clusters of low probability**: regional contact problems or localized artifacts (e.g., lateral muscle tension).

Adjust the rejection threshold based on overall recording noise, channel count (higher-density caps yield tighter distributional estimates), and how conservatively you want to flag borderline channels.
