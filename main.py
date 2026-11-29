#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from
MAKEFUN_INPUT_DIR/<stem>.in and writes {"label": ..., "onset_time": ...}
to MAKEFUN_OUTPUT_DIR/<stem>.out. Standard library only.

Method: separate inactive floor readings from active ones, reject sensor
glitches, apply the insufficient-data rules, then scan candidate onsets
with a robust two-level fit on log values and classify the post-onset
shape (keeps rising / flat plateau / recovers / nothing).
"""

import json
import math
import os
import statistics
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")

MIN_ACTIVE = 15          # rule A: fewer active readings -> insufficient
MIN_SPAN = 14.0          # rule B: active span under 14 days -> insufficient
MIN_PRE = 6              # confirmed change: readings strictly before onset
MIN_PRE_SPAN = 10.0      # ... spanning at least 10 days
MIN_POST = 7             # confirmed change: readings at/after onset
MIN_POST_SPAN = 14.0     # ... spanning at least 14 days


def _median(xs):
    return statistics.median(xs)


def _mad(xs, centre):
    return _median([abs(x - centre) for x in xs]) or 0.0


def floor_threshold(values):
    """Return a value below which readings count as inactive floor.

    Looks for the widest gap in log space among values below the median:
    floor readings cluster far below the active baseline. Falls back to a
    fraction of the upper-half median when that excludes only a minority.
    """
    logs = sorted(math.log(v) for v in values if v > 0)
    if len(logs) < 4:
        return 0.0
    med = logs[len(logs) // 2]
    best_gap, best_mid = 0.0, None
    for a, b in zip(logs, logs[1:]):
        if a > med:
            break
        if b - a > best_gap:
            best_gap, best_mid = b - a, math.exp((a + b) / 2.0)
    if best_mid is not None and best_gap > math.log(3.0):
        return best_mid
    upper = _median(logs[len(logs) // 2:])
    cand = 0.35 * math.exp(upper)
    below = sum(1 for v in values if v <= cand)
    if 0 < below < 0.4 * len(values):
        return cand
    return 0.0


def clean_glitches(times, logs):
    """Drop isolated single-reading spikes (sensor glitches).

    A reading is a glitch when it jumps far from the rolling median of its
    neighbours while those neighbours agree with each other.
    Returns the kept (times, logs); the caller keeps the full active list
    for the rule A/B time calculations.
    """
    n = len(logs)
    if n < 5:
        return times, logs
    keep_t, keep_y = [], []
    for i in range(n):
        lo, hi = max(0, i - 2), min(n, i + 3)
        near = logs[lo:i] + logs[i + 1:hi]
        centre = _median(near)
        spread = _mad(near, centre)
        dev = abs(logs[i] - centre)
        if dev > max(0.7, 6.0 * (spread or 0.05)) and len(near) >= 3:
            continue  # isolated glitch
        keep_t.append(times[i])
        keep_y.append(logs[i])
    return keep_t, keep_y


def noise_level(logs):
    """Robust per-reading noise from successive differences."""
    if len(logs) < 3:
        return 0.05
    diffs = [abs(b - a) for a, b in zip(logs, logs[1:])]
    return max(0.02, 1.4826 * _median(diffs) / math.sqrt(2.0))


def third_medians(times, logs, start):
    """Medians of the early / middle / late thirds after index start."""
    seg = logs[start:]
    if not seg:
        return (0.0, 0.0, 0.0)
    k = max(1, len(seg) // 3)
    return (_median(seg[:k]), _median(seg[k:2 * k]), _median(seg[2 * k:]))


def step_onset(times, logs, centre):
    """Best two-level (L1) step location near the scan's split.

    A threshold crossing is fooled by noise wiggles just below the new
    plateau; the split minimising absolute deviation from each side's
    median sits on the actual jump. Only splits near the scan's best
    split are tried, so this stays fast on long series.
    """
    best = None
    for j in range(max(6, centre - 20), min(len(logs) - 6, centre + 21)):
        pre = _median(logs[:j])
        post = _median(logs[j:])
        cost = sum(abs(y - pre) for y in logs[:j])
        cost += sum(abs(y - post) for y in logs[j:])
        if best is None or cost < best[0]:
            best = (cost, j)
    return times[best[1]]


def find_onset(times, logs, pre_med, delta, noise):
    """First sustained departure from the pre-onset baseline.

    The crossing level sits a quarter of the way up the change, so a
    gradual rise is caught near its start and an abrupt step at its
    first elevated reading; linear interpolation puts the onset inside
    the bracketing gap when the change spans an inactive period.
    """
    level = pre_med + max(2.5 * noise, 0.12 * delta)
    hold = pre_med + max(3.0 * noise, 0.3 * delta)
    for i in range(1, len(logs)):
        # A restart transient rises briefly and decays: require the
        # elevation to still hold a dozen readings later, not just now.
        near = logs[i + 1:i + 6]
        later = logs[i + 8:i + 16]
        if logs[i] > level and near and _median(near) > level:
            if later and len(later) >= 3 and _median(later) <= hold:
                continue
            t0, t1 = times[i - 1], times[i]
            y0, y1 = logs[i - 1], logs[i]
            if y1 > y0 and t1 > t0:
                frac = (level - y0) / (y1 - y0)
                return t0 + max(0.0, min(1.0, frac)) * (t1 - t0)
            return t1
    return times[-1]


def classify(times, values):
    """Return (label, onset_time) for one series."""
    th = floor_threshold(values)
    act = [(t, math.log(v)) for t, v in zip(times, values) if v > th]
    if len(act) < MIN_ACTIVE:
        return "insufficient_data", None
    at = [p[0] for p in act]
    if at[-1] - at[0] < MIN_SPAN:
        return "insufficient_data", None
    ct, cy = clean_glitches(at, [p[1] for p in act])
    n = len(cy)
    noise = noise_level(cy)

    # Scan candidate onsets under the confirmation constraints.
    best = None  # (z, j, pre_med, delta)
    for j in range(MIN_PRE, n - MIN_POST + 1):
        if ct[j - 1] - ct[0] < MIN_PRE_SPAN:
            continue
        if ct[-1] - ct[j] < MIN_POST_SPAN:
            continue
        pre = _median(cy[:j])
        post = _median(cy[j:])
        delta = post - pre
        if delta <= 0:
            continue
        se = noise * math.sqrt(1.0 / j + 1.0 / (n - j))
        z = delta / max(se, 1e-9)
        if best is None or z > best[0]:
            best = (z, j, pre, delta)
    if best is None or best[0] < 4.0 or best[3] < 0.12:
        return tail_check(ct, cy, noise)
    _, j, pre, delta = best

    # Rule C / ambiguity: a change whose post-onset group is too thin or
    # too short to confirm is not a confirmed change.
    if n - j < MIN_POST or ct[-1] - ct[j] < MIN_POST_SPAN:
        return "insufficient_data", None

    onset = None
    early, mid, late = third_medians(ct, cy, j)
    peak = max(early, mid, late)
    if late - mid > max(0.12, 2.5 * noise) and late > pre:
        label = "sustained_rise"
    elif late - pre < 0.5 * (peak - pre):
        label = "spike_recovery"
    else:
        label = "step_stable"
    if label == "step_stable":
        onset = step_onset(ct, cy, j)
    else:
        onset = find_onset(ct, cy, pre, delta, noise)
    return label, onset


def tail_check(times, logs, noise):
    """Rule C: a clear departure confined to the last 2-5 readings.

    A lone glitch, a restart transient or a return to an earlier high
    regime does not count; only a sustained tail elevation does.
    """
    pre = _median(logs[:max(1, len(logs) - 5)])
    level = pre + max(3.0 * noise, 0.2)
    tail = 0
    for y in reversed(logs):
        if y > level:
            tail += 1
        else:
            break
    if 2 <= tail <= 5:
        first_elev = times[len(times) - tail]
        last_pre = times[len(times) - tail - 1]
        mid = 0.5 * (last_pre + first_elev)
        if times[-1] - mid < 7.0:
            return "insufficient_data", None
    if tail >= 6:
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), encoding="utf-8") as fh:
            case = json.load(fh)
        label, onset = classify(case["timestamps"], case["values"])
        if label in ("no_change", "insufficient_data"):
            onset = None
        elif onset is not None:
            onset = min(max(onset, case["timestamps"][0]),
                        case["timestamps"][-1])
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
