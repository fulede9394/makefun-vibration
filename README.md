# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/fulede9394/makefun-vibration/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/fulede9394/makefun-vibration/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
($20): read an irregularly sampled vibration series, classify its
underlying trend, and estimate the onset of any sustained or temporary
change.

## Run

```sh
MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=/tmp/vib-out python3 main.py
```

`main.py` (Python 3.13, standard library only) reads each `.in` JSON
line in the input directory and writes the matching `.out` line with
`{"label": ..., "onset_time": ...}`.

## Method

1. **Floor separation** — inactive floor readings sit far below the
   active baseline in log space; the widest low log-gap (or a fraction
   of the upper-half median) marks them, so gaps and restarts do not
   masquerade as changes.
2. **Glitch rejection** — isolated single readings far from their
   neighbours' rolling median are dropped (glitches still count toward
   the rule A/B time span).
3. **Insufficient-data rules** — fewer than 15 active readings, or an
   active span under 14 days, or a clear departure confined to the
   last 2–5 readings within 7 days (rule C).
4. **Onset scan** — every split satisfying the confirmation
   constraints (≥6 pre-onset readings spanning ≥10 days, ≥7 post-onset
   spanning ≥14 days) is scored by a robust two-level fit on log
   values; the best split gives the onset, interpolated at the first
   sustained departure from the pre-onset baseline.
5. **Classification** — post-onset thirds decide: still rising at the
   end → `sustained_rise`; recovered toward the baseline →
   `spike_recovery`; flat at the new level → `step_stable`; no
   significant departure → `no_change`.

## Dev results

8/8 public examples pass (label and onset within tolerance).
