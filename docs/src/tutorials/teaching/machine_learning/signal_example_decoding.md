# Simulate Decoding: MVPA Playground

Interactive simulator for time-resolved multivariate pattern classification (MVPA/decoding) on synthetic EEG data.

![Simulate Decoding](../../../public/tutorials/signal_example_decoding.png)

## What It Shows

| Element | Description |
|---------|-------------|
| Blue/Red lines | Mean ERP waveforms for Condition A and B (channel average), with ±1 SE shading |
| Black line | Time-resolved SVM classification accuracy |
| Grey dashed line | 50% chance level (no decodable difference between conditions) |

At each time point, a Support Vector Machine (SVM) classifier attempts to distinguish the two conditions from the spatial pattern of activity across channels. Accuracy above chance indicates that the multichannel response differs reliably between conditions at that latency.

## Key Concepts

**Multivariate vs. univariate:** a t-test compares one channel at a time. MVPA evaluates the *joint pattern* across all channels simultaneously, using spatial covariation that univariate tests miss. Adding informative channels can therefore improve decoding even when single-channel effects are modest.

**Cross-validation:** trials are split into training and test sets so the SVM is evaluated on held-out data it has not seen. This guards against **overfitting** (fitting noise patterns that do not generalize).

**Effect size and SNR:** Signal Strength sets the separation between the two conditions. With zero signal, accuracy fluctuates around 50% (chance). Higher signal raises accuracy, while high noise or low trial counts degrade classification even when a true effect is present.

## Things to Try

1. **Default settings:** press **Decode!** to see accuracy rise above chance during the effect window.
2. **Null signal:** set Signal Strength = 0 and decode → accuracy fluctuates around 50% (null distribution).
3. **Strong signal:** set Signal Strength = 3 → accuracy approaches 100%.
4. **Multivariate advantage:** compare N Channels = 1 against N Channels = 10; adding channels increases classification accuracy.
5. **Trial count:** compare N Trials = 10 (noisy, unstable curve) against N Trials = 200 (smooth, stable curve).
6. **Temporal localization:** shift Effect Onset to 0.5 s to move the accuracy peak, and adjust Duration to widen or narrow it.

## Controls

| Control | Range | Description |
|---------|-------|-------------|
| Signal Strength | 0–3 | Amplitude of the condition difference |
| Noise Level | 0.1–5 | Background noise amplitude |
| N Trials | 10–200 | Trials per condition |
| N Channels | 1–10 | Number of EEG channels (SVM features) |
| Effect Onset | −0.2–0.8 s | When the condition difference begins |
| Effect Duration | 0.05–0.8 s | How long the condition difference lasts |
| Decode! | button | Runs the SVM classification |

## See Also

- [Simulate ERP](../erp/simulate_erp.md): how trial averaging extracts signals from noise
- [Signal Example: Composition](../signal_processing/signal_example_composition.md): signal composition and filtering
- [Signal Example: Time-Frequency](../signal_processing/signal_example_tf.md): time-frequency analysis methods
- Grootswagers, T., Wardle, S. G., & Carlson, T. A. (2017). Decoding dynamic brain patterns from evoked responses: a tutorial on multivariate pattern analysis applied to time series neuroimaging data. *Journal of Cognitive Neuroscience*, 29(4), 677–697.

## Code

```julia
using EegFun
EegFun.signal_example_decoding()
```
