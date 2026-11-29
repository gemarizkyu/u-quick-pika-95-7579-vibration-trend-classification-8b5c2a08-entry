#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from a .in file in
MAKEFUN_INPUT_DIR (default /input) and writes one JSON line
{"label": ..., "onset_time": ...} to the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output).

Method (stdlib only, deterministic, no wall clock, no randomness):
  1. Split "floor" readings (low values logged while the sensor is inactive)
     from active readings with the largest multiplicative gap in the lower
     half of the sorted values.
  2. Flag isolated glitches (a reading far from both its neighbours).
  3. Apply the insufficient-data rules A (fewer than 15 active readings)
     and B (active span under 14 days).
  4. Smooth the log-values with a median over 1-day bins and a +/-4 day
     window (averages out daily/weekly cycles and heavy-tailed noise),
     detect the first sustained departure from the early baseline, refine
     the onset from the raw readings, then classify the post-onset shape
     as sustained_rise / step_stable / spike_recovery / no_change.
"""

import json
import math
import os
import statistics
import sys

# log10 departure that counts as a real change (about 13.5 percent).
MIN_DEP_LOG = 0.055
# Half-width of the smoothing window, in days.
SMOOTH_DAYS = 4.0
# A reading is a glitch when it is this far from both neighbours.
GLITCH_HI = 2.2
GLITCH_LO = 0.45


def median(xs):
    return statistics.median(xs)


def mad_sigma(xs, centre):
    """Robust sigma from the median absolute deviation."""
    if not xs:
        return 0.0
    dev = median([abs(x - centre) for x in xs])
    return 1.4826 * dev


def detect_floor(values):
    """Return a boolean list: True where the reading is an inactive floor.

    Floor readings sit far below the active bulk.  In the sorted values the
    jump from the floor cluster to the active bulk is the largest
    multiplicative gap in the lower half of the series.  A gap of at least
    1.4x with at least two readings below it is a floor split; anything
    smaller is ordinary noise, so no split is made.
    """
    n = len(values)
    active = [True] * n
    if n < 4:
        return active
    order = sorted(range(n), key=lambda i: values[i])
    sv = [values[i] for i in order]
    best_k, best_ratio = -1, 1.0
    for k in range(1, n // 2):
        if sv[k] <= 0:
            continue
        ratio = sv[k + 1] / sv[k] if sv[k] > 0 else 1.0
        if ratio > best_ratio:
            best_ratio, best_k = ratio, k
    if best_k >= 1 and best_ratio >= 1.4:
        for i in order[: best_k + 1]:
            active[i] = False
    return active


def flag_glitches(t, v):
    """Return a boolean list: True where an active reading is a glitch.

    A glitch is an isolated reading far above or far below both its
    neighbours.  A step or ramp is not a glitch: its readings agree with
    the readings that follow them.
    """
    n = len(v)
    glitch = [False] * n
    for j in range(n):
        prev = [v[k] for k in range(max(0, j - 3), j)]
        nxt = [v[k] for k in range(j + 1, min(n, j + 4))]
        if not prev or not nxt:
            continue
        pm, nm = median(prev), median(nxt)
        if v[j] > GLITCH_HI * max(pm, nm) or v[j] < GLITCH_LO * min(pm, nm):
            glitch[j] = True
    return glitch


def bin_series(t, lv):
    """Collapse readings into 1-day bins; each bin holds the median log value.

    Bursts of many readings on one day collapse to a single point, and the
    per-day median averages out intraday cycles.
    """
    bins = {}
    for tj, lj in zip(t, lv):
        bins.setdefault(math.floor(tj), []).append(lj)
    times = sorted(bins)
    return times, [median(bins[b]) for b in times]


def smooth_series(bt, bv, half_days=SMOOTH_DAYS):
    """Median of bin values within +/-half_days of each bin time."""
    out = []
    lo = 0
    for j, tj in enumerate(bt):
        while bt[lo] < tj - half_days:
            lo += 1
        hi = j
        while hi + 1 < len(bt) and bt[hi + 1] <= tj + half_days:
            hi += 1
        out.append(median(bv[lo : hi + 1]))
    return out


def find_departure(bt, s, base, thr):
    """First bin where the smoothed level departs from base and stays out.

    A departure counts when the bin itself is above base + thr and the
    median of the next seven bins is too (or of all remaining bins when
    fewer than seven are left, which is how a tail departure is caught).
    Returns the bin index or None.
    """
    for j in range(len(bt)):
        if s[j] <= base + thr:
            continue
        nxt = s[j + 1 : j + 8]
        if nxt and median(nxt) > base + thr:
            return j
        if not nxt:
            return j
    return None


def refine_onset(at, av, base, thr, dep_time):
    """Onset from the raw readings near the smoothed departure.

    The onset is the midpoint between the last baseline-consistent reading
    and the first reading that departs and stays departed (at least 4 of
    the next 5 readings above base + thr).  It may fall in a sampling gap.
    Only readings near the smoothed departure are considered, so an early
    restart transient can never be mistaken for the onset.
    """
    lv = [math.log10(x) for x in av]
    lo = dep_time - 14.0
    hi = dep_time + 7.0
    d = None
    for j in range(len(at)):
        if at[j] < lo or at[j] > hi:
            continue
        if lv[j] <= base + thr:
            continue
        following = lv[j + 1 : j + 6]
        if following and sum(1 for x in following if x > base + thr) >= min(4, len(following)):
            d = j
            break
        if not following:
            d = j
            break
    if d is None:
        return dep_time
    if d == 0:
        return at[0]
    return (at[d - 1] + at[d]) / 2.0


def classify(t, v, active, glitch):
    """Return (label, onset_time) for one series."""
    at = [tj for tj, a in zip(t, active) if a]
    av = [vj for vj, a in zip(v, active) if a]
    if len(at) < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    # Value analysis uses active readings with glitches removed.
    ct = [tj for tj, g in zip(at, glitch) if not g]
    cv = [vj for vj, g in zip(av, glitch) if not g]
    if len(ct) < 15:
        ct, cv = at, av
    clv = [math.log10(x) for x in cv]
    bt, bv = bin_series(ct, clv)
    s = smooth_series(bt, bv)

    # Baseline and noise from the first quarter of the smoothed series.
    q = max(6, len(bt) // 4)
    base = median(s[:q])
    sigma = mad_sigma(s[:q], base)
    thr = max(MIN_DEP_LOG, 2.5 * sigma)

    dep = find_departure(bt, s, base, thr)
    if dep is None:
        return "no_change", None

    # Re-estimate the baseline from the bins before the departure, but
    # keep the noise threshold from the first quarter: the pre-departure
    # segment of a slow rise drifts upward, which would inflate sigma
    # and hide the change itself.
    if dep >= 6:
        base = median(s[:dep])
        dep2 = find_departure(bt, s, base, thr)
        if dep2 is not None:
            dep = dep2

    onset = refine_onset(ct, cv, base, thr, bt[dep])

    # Confirmation: at least 6 active readings strictly before onset
    # spanning at least 10 days, and at least 7 at or after onset
    # spanning at least 14 days.  Anything less is not a confirmed
    # change (rules A/B/C and the ambiguous zone).
    pre = [tj for tj in at if tj < onset]
    post = [tj for tj in at if tj >= onset]
    if len(pre) < 6 or (pre and pre[-1] - pre[0] < 10.0):
        return "insufficient_data", None
    if len(post) < 7 or (post and post[-1] - post[0] < 14.0):
        return "insufficient_data", None

    # Post-onset shape from the smoothed series.
    post_s = [(tj, sj) for tj, sj in zip(bt, s) if tj >= onset]
    post_vals = [sj for _, sj in post_s]
    if not post_vals:
        return "insufficient_data", None
    peak = max(post_vals)
    span = post_s[-1][0] - post_s[0][0]
    tail_start = post_s[0][0] + 0.85 * span if span > 0 else post_s[-1][0]
    end_level = median([sj for tj, sj in post_s if tj >= tail_start])
    if len(post_vals) >= 4:
        mid_q = median(post_vals[len(post_vals) // 2 : 3 * len(post_vals) // 4])
        late_q = median(post_vals[3 * len(post_vals) // 4 :])
    else:
        mid_q = late_q = end_level

    # Recovered most of the way back to baseline: a spike.
    if peak > base + thr and end_level <= base + 0.45 * (peak - base):
        return "spike_recovery", onset
    # Still climbing in the last quarter: a sustained rise.
    if late_q > mid_q + 0.035:
        return "sustained_rise", onset
    # Reached a plateau and stayed there: a step.
    return "step_stable", onset


def solve_case(data):
    t = [float(x) for x in data["timestamps"]]
    v = [float(x) for x in data["values"]]
    if len(t) != len(v) or len(t) < 4:
        return {"label": "insufficient_data", "onset_time": None}
    pairs = sorted(zip(t, v))
    t = [p[0] for p in pairs]
    v = [p[1] for p in pairs]
    active = detect_floor(v)
    at = [tj for tj, a in zip(t, active) if a]
    av = [vj for vj, a in zip(v, active) if a]
    glitch = [False] * len(at)
    if len(at) >= 4:
        glitch = flag_glitches(at, av)
    label, onset = classify(t, v, active, glitch)
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    ins = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if not ins:
        sys.exit("no .in file in %s" % in_dir)
    for name in ins:
        stem = name[: -len(".in")]
        with open(os.path.join(in_dir, name), encoding="utf-8") as fh:
            data = json.loads(fh.read())
        result = solve_case(data)
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(result) + "\n")


if __name__ == "__main__":
    main()
