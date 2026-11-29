# u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-entry

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/gemarizkyu/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-entry/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/gemarizkyu/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-entry/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classify an irregularly sampled vibration series and estimate when its
baseline changed. `main.py` (Python 3.13, standard library only) reads one
JSON line `{"timestamps": [...], "values": [...]}` from a `.in` file in
`MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line
`{"label": ..., "onset_time": ...}` to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`).

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`.

## Method

1. **Floor split** — readings logged while the sensor is inactive sit far
   below the active bulk. The largest multiplicative gap in the lower half
   of the sorted values (at least 1.4x, at least two readings below it)
   separates inactive floor readings from active ones.
2. **Glitch filter** — an isolated reading far above or far below both of
   its neighbours is a sensor glitch and is ignored for values (but still
   counts as an active reading for the data rules).
3. **Insufficient-data rules** — fewer than 15 active readings, or an
   active span under 14 days, means `insufficient_data`. A departure that
   cannot be confirmed (fewer than 6 pre-onset readings spanning 10 days,
   or fewer than 7 post-onset readings spanning 14 days) is also
   `insufficient_data`, which covers the tail-departure rule.
4. **Smoothing** — log-values are collapsed into 1-day bins (median) and
   smoothed with a median over a +/-4 day window, which averages out daily
   and weekly cycles and heavy-tailed noise.
5. **Departure + onset** — the first bin where the smoothed level departs
   from the early baseline and stays out marks the change; the onset is
   refined from the raw readings near that departure (midpoint between the
   last baseline-consistent reading and the first departed one), so it may
   fall inside a sampling gap.
6. **Shape** — the post-onset smoothed level decides: recovered most of
   the way back to baseline is `spike_recovery`; still climbing in the
   last quarter is `sustained_rise`; a plateau that holds is
   `step_stable`.

## Run it

```sh
mkdir -p /tmp/in /tmp/out
cp <case>.in /tmp/in/
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out python3 main.py
cat /tmp/out/<case>.out
```

## Local grade

8/8 public examples pass with the kit scorer (score 100), and 12 synthetic
cases (tail-departure rule, short-span rule, step across a gap, two-stage
and accelerating rises, weekly cycles, restart transients, n=30000) all
classify as expected. Worst case runs in ~0.2 s, inside the 1.2 s cap.
