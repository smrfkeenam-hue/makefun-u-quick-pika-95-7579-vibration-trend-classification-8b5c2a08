# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![make.fun rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/smrfkeenam-hue/makefun-u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![make.fun reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/smrfkeenam-hue/makefun-u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): classify a vibration time series and estimate the onset of any change.

## Usage

`main.py` (Python 3.13, standard library only) reads a UTF-8 JSON line
`{"timestamps": [...], "values": [...]}` from a `.in` file in
`MAKEFUN_INPUT_DIR` (default `/input`) and writes a UTF-8 JSON line
`{"label": ..., "onset_time": ...}` to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`).

## Labels

- `sustained_rise` — the baseline keeps rising through the end.
- `step_stable` — a persistent higher plateau.
- `spike_recovery` — a multi-reading, multi-day elevation that peaks
  then recovers toward the earlier baseline.
- `no_change` — essentially unchanged, including negligible drift.
- `insufficient_data` — rules A (fewer than 15 active readings),
  B (active span under 14 days), or C (a clear upward departure only
  at the very end with 2–5 elevated readings inside 7 days).

## How it works

1. Split off low inactive "floor" readings by the largest
   multiplicative gap below half the 98th-percentile level, with guards
   so a real step or spike is not mistaken for a floor.
2. Apply insufficient-data rules A and B on the active readings.
3. Drop isolated glitches — a reading counts as a glitch only when
   both immediate neighbours sit near the local level, so a run of
   two or more elevated readings (a spike) survives.
4. Find the departure in 5-reading window medians (log scale) against
   a robust baseline (25th percentile), with persistence checks and a
   reading-level fallback for short spikes.
5. Classify the post-onset shape from window thirds plus the post
   slope; a reading-level peak check catches spikes diluted in the
   window medians.
6. Refine the onset from the reading-level transition (breakpoint fit
   for rises), then gate the result with the confirmation rules
   (≥6 pre-onset readings spanning ≥10 days, ≥7 post-onset spanning
   ≥14 days) and rule C.

## License

MIT — see `LICENSE`.
